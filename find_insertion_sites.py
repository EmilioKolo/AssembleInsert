#!/usr/bin/env python3

"""
find_insertion_sites.py - Identify and assemble insertion sites from ONT long reads

This script takes:
  - one or more ONT FASTQ files (optionally gzip-compressed)
  - a reference genome FASTA (without the insertion)
  - the insertion sequence FASTA

It then:
  1. Builds a hybrid reference (genome + insertion as an extra contig).
  2. Maps the concatenated reads to the hybrid reference with minimap2.
  3. Parses chimeric alignments (SA tag) to find reads that span the insertion
     junction.  Breakpoints are clustered to call insertion sites.
  4. For each insertion site, extracts all reads mapping within ±flank of the
     breakpoint (plus any reads mapping to the insertion) and performs a local
     de novo assembly with Flye.
  5. Aligns the extracted reads back to the assembled contig to produce a
     sorted, indexed BAM for visualisation (e.g. in IGV).
  6. Generates a coverage bedgraph and, if matplotlib is installed, a
     coverage plot highlighting the insertion cassette.
  7. Writes a summary table (CSV) with key statistics for each insertion site.

Requirements (must be in $PATH):
    minimap2, samtools, flye
    Python packages: pysam, BioPython
    Optional for plots: matplotlib
"""

import argparse
import csv
import gzip
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pysam
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

# Optional plotting
try:
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    MATPLOTLIB_AVAILABLE = True
except ImportError:
    MATPLOTLIB_AVAILABLE = False


def check_tools():
    """Verify that required external tools are available."""
    required = ["minimap2", "samtools", "flye"]
    missing = [tool for tool in required if shutil.which(tool) is None]
    if missing:
        sys.exit(f"Missing required tools: {', '.join(missing)}. Please install them and ensure they are in $PATH.")


def build_hybrid_reference(genome_fa: str, insertion_fa: str, insert_name: str, out_fa: str):
    """Concatenate genome and insertion into a single FASTA file and index it."""
    records = list(SeqIO.parse(genome_fa, "fasta"))
    ins_records = list(SeqIO.parse(insertion_fa, "fasta"))
    if not ins_records:
        sys.exit("No records found in insertion FASTA.")
    ins_seq = ins_records[0].seq
    insert_rec = SeqRecord(ins_seq, id=insert_name, description="")
    records.append(insert_rec)
    SeqIO.write(records, out_fa, "fasta")
    subprocess.run(["samtools", "faidx", out_fa], check=True)


def minimap2_index(ref_fa: str):
    """Build a minimap2 index for the reference if not present."""
    mmi = f"{ref_fa}.mmi"
    if not os.path.exists(mmi):
        subprocess.run(["minimap2", "-d", mmi, ref_fa], check=True, stderr=subprocess.DEVNULL)


def concatenate_and_map(fastq_files: list, hybrid_fa: str, threads: int, out_bam: str):
    """Concatenate input FASTQ (gzip supported) and map to hybrid reference, producing sorted BAM."""
    minimap2_index(hybrid_fa)
    mmi = f"{hybrid_fa}.mmi"

    # Generator to stream concatenated files
    def fastq_bytes():
        for fpath in fastq_files:
            opener = gzip.open if fpath.endswith(".gz") else open
            with opener(fpath, "rb") as fh:
                yield from fh

    # minimap2 | samtools view -bS | samtools sort
    p1 = subprocess.Popen(["minimap2", "-t", str(threads), "-ax", "map-ont", mmi, "-"],
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE)
    p2 = subprocess.Popen(["samtools", "view", "-@", str(threads), "-bS", "-"],
                          stdin=p1.stdout, stdout=subprocess.PIPE)
    p3 = subprocess.Popen(["samtools", "sort", "-@", str(threads), "-o", out_bam, "-"],
                          stdin=p2.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    p1.stdout.close()
    p2.stdout.close()

    # Feed data into minimap2
    try:
        for chunk in fastq_bytes():
            p1.stdin.write(chunk)
    except BrokenPipeError:
        pass
    finally:
        p1.stdin.close()

    # Wait for all to finish
    p1.wait()
    p2.wait()
    out, err = p3.communicate()
    if p3.returncode != 0:
        sys.exit(f"samtools sort failed: {err.decode()}")
    subprocess.run(["samtools", "index", out_bam], check=True)


def find_breakpoints(bam_path: str, insert_name: str, min_support: int, cluster_window: int):
    """
    Return list of (chrom, pos, strand, support) for each insertion site.
    """
    samfile = pysam.AlignmentFile(bam_path, "rb")
    junctions = []  # (chrom, pos, strand)

    for read in samfile.fetch():
        if read.is_unmapped or read.is_supplementary:
            continue
        if not read.has_tag("SA"):
            continue

        chrom_prim = samfile.get_reference_name(read.reference_id)
        sa_entries = read.get_tag("SA").rstrip(";").split(";")
        for sa in sa_entries:
            fields = sa.split(",")
            if len(fields) < 4:
                continue
            sa_chr, sa_pos, sa_strand = fields[0], int(fields[1]), fields[2]

            if chrom_prim == insert_name and sa_chr != insert_name:
                junctions.append((sa_chr, sa_pos, sa_strand))
            elif sa_chr == insert_name and chrom_prim != insert_name:
                genome_strand = "-" if read.is_reverse else "+"
                junctions.append((chrom_prim, read.reference_start, genome_strand))

    samfile.close()

    # Cluster by (chromosome, strand)
    clusters = defaultdict(list)
    for chrom, pos, strand in junctions:
        clusters[(chrom, strand)].append(pos)

    insertion_sites = []
    for (chrom, strand), positions in clusters.items():
        positions.sort()
        if not positions:
            continue
        curr = [positions[0]]
        for p in positions[1:]:
            if p - curr[-1] <= cluster_window:
                curr.append(p)
            else:
                if len(curr) >= min_support:
                    median_pos = int(sorted(curr)[len(curr) // 2])
                    insertion_sites.append((chrom, median_pos, strand, len(curr)))
                curr = [p]
        if len(curr) >= min_support:
            median_pos = int(sorted(curr)[len(curr) // 2])
            insertion_sites.append((chrom, median_pos, strand, len(curr)))

    return insertion_sites


def extract_reads_for_site(
    bam_path: str,
    chrom: str,
    pos: int,
    flank: int,
    insert_name: str,
    out_fastq: str,
    threads: int
):
    """Extract reads from the genomic window and the insertion contig into a FASTQ."""
    samfile = pysam.AlignmentFile(bam_path, "rb")
    read_names = set()
    region = f"{chrom}:{max(0, pos - flank)}-{pos + flank}"

    for read in samfile.fetch(region=region):
        read_names.add(read.query_name)
    for read in samfile.fetch(insert_name):
        read_names.add(read.query_name)

    # Retrieve sequences (inefficient but acceptable for extracted subsets)
    read_seqs = {}
    for read in samfile.fetch():
        if read.query_name in read_names and read.query_name not in read_seqs:
            seq = read.query_sequence
            qual = read.query_qualities
            if seq is not None and qual is not None:
                read_seqs[read.query_name] = (seq, qual)
    samfile.close()

    with open(out_fastq, "w") as fq:
        for name, (seq, qual) in read_seqs.items():
            qual_str = "".join(chr(q + 33) for q in qual)
            fq.write(f"@{name}\n{seq}\n+\n{qual_str}\n")


def assemble_and_extract_insertion_contig(
    read_fastq: str,
    insertion_fa: str,
    out_dir: str,
    threads: int
) -> str|None:
    """Run Flye, then identify the contig containing the insertion, return its FASTA path."""
    os.makedirs(out_dir, exist_ok=True)
    flye_out = os.path.join(out_dir, "flye")
    subprocess.run([
        "flye", "--nano-raw", read_fastq,
        "--out-dir", flye_out,
        "--threads", str(threads),
        "--scaffold"
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    assembly_fa = os.path.join(flye_out, "assembly.fasta")
    if not os.path.exists(assembly_fa):
        print(f"Flye produced no assembly for {out_dir}", file=sys.stderr)
        return None

    # Align insertion to assembly, parse SAM text for contig names
    align_proc = subprocess.run(
        ["minimap2", "-t", str(threads), "-a", assembly_fa, insertion_fa],
        capture_output=True, text=True, check=True
    )
    contig_hits = set()
    for line in align_proc.stdout.splitlines():
        if line.startswith("@"):
            continue
        cols = line.split("\t")
        if len(cols) >= 3 and cols[2] != "*":
            contig_hits.add(cols[2])

    if not contig_hits:
        print(f"Warning: insertion not found in assembly for {out_dir}", file=sys.stderr)
        return None

    target_contig = list(contig_hits)[0]
    for rec in SeqIO.parse(assembly_fa, "fasta"):
        if rec.id == target_contig:
            final_fa = os.path.join(out_dir, "insertion_contig.fa")
            SeqIO.write([rec], final_fa, "fasta")
            return final_fa
    return None


def create_visualizations(contig_fa: str, read_fastq: str, out_dir: str,
                          threads: int, insert_name: str, output_prefix: str,
                          plot: bool = True):
    """
    Align extracted reads to the assembled contig, produce:
      - sorted, indexed BAM (reads_vs_contig.bam)
      - coverage bedgraph (coverage.bedgraph)
      - coverage plot (coverage.pdf) if matplotlib is available
    Returns (bam_path, bedgraph_path, mean_coverage)
    """
    # Align reads to the contig
    bam_out = os.path.join(out_dir, "reads_vs_contig.bam")
    bam_sorted = f"{output_prefix}_reads_vs_contig.bam"
    # minimap2 -> samtools sort
    with open(bam_sorted, "wb") as fout:
        p1 = subprocess.Popen(["minimap2", "-t", str(threads), "-ax", "map-ont", contig_fa, read_fastq],
                              stdout=subprocess.PIPE)
        p2 = subprocess.Popen(["samtools", "sort", "-@", str(threads), "-o", "-", "-"],
                              stdin=p1.stdout, stdout=fout)
        p1.stdout.close()
        p2.wait()
        p1.wait()
        if p1.returncode != 0 or p2.returncode != 0:
            raise RuntimeError("Alignment of reads to contig failed")
    subprocess.run(["samtools", "index", bam_sorted], check=True)

    # Coverage bedgraph using samtools depth
    bedgraph_path = f"{output_prefix}_coverage.bedgraph"
    with open(bedgraph_path, "w") as bg:
        # samtools depth -a prints all positions, 0 coverage included
        subprocess.run(["samtools", "depth", "-a", bam_sorted], stdout=bg, check=True)

    # Compute mean coverage
    depths = []
    with open(bedgraph_path) as f:
        for line in f:
            _, _, depth = line.strip().split()
            depths.append(int(depth))
    mean_cov = sum(depths) / len(depths) if depths else 0.0

    # Plot coverage if possible and requested
    if plot and MATPLOTLIB_AVAILABLE:
        plot_path = f"{output_prefix}_coverage_plot.pdf"
        try:
            positions = range(1, len(depths) + 1)
            plt.figure(figsize=(10, 3))
            plt.fill_between(positions, depths, step="pre", alpha=0.6)
            plt.xlabel("Position along contig (bp)")
            plt.ylabel("Coverage")
            plt.title(f"Read coverage on assembled contig\n{os.path.basename(out_dir)}")
            # Optionally mark insertion cassette location? We don't know exactly, skip.
            plt.tight_layout()
            plt.savefig(plot_path)
            plt.close()
        except Exception as e:
            print(f"  Could not generate plot: {e}", file=sys.stderr)

    return bam_sorted, bedgraph_path, mean_cov


def main():
    parser = argparse.ArgumentParser(
        description="Find insertion sites of a provided sequence using ONT long reads and assemble flanking regions."
    )
    parser.add_argument("-g", "--genome", required=True, help="Reference genome FASTA (without insertion).")
    parser.add_argument("-i", "--insertion", required=True, help="Insertion sequence FASTA.")
    parser.add_argument("-f", "--flank", type=int, default=50000, help="Flanking distance on each side (bp). Default 50000.")
    parser.add_argument("-t", "--threads", type=int, default=8, help="Number of CPU threads.")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory.")
    parser.add_argument("--insert-name", default="INSERT", help="Name of insertion contig in hybrid reference (default: INSERT).")
    parser.add_argument("--min-support", type=int, default=3, help="Minimum split reads to call an insertion (default: 3).")
    parser.add_argument("--cluster-window", type=int, default=500, help="Distance in bp for clustering breakpoints (default: 500).")
    parser.add_argument("--no-plots", action="store_true", help="Disable generation of coverage plots (even if matplotlib is available).")
    parser.add_argument("fastq", nargs="+", help="One or more FASTQ files (gzipped allowed).")
    args = parser.parse_args()

    check_tools()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    hybrid_fa = outdir / "hybrid_ref.fa"
    align_bam = outdir / "aligned.bam"
    breakpoints_bed = outdir / "insertion_sites.bed"
    assemblies_dir = outdir / "assemblies"
    summary_csv = outdir / "insertion_summary.csv"

    print("Building hybrid reference...")
    build_hybrid_reference(args.genome, args.insertion, args.insert_name, str(hybrid_fa))

    print("Mapping reads to hybrid reference...")
    concatenate_and_map(args.fastq, str(hybrid_fa), args.threads, str(align_bam))

    print("Finding insertion breakpoints...")
    sites = find_breakpoints(str(align_bam), args.insert_name, args.min_support, args.cluster_window)

    if not sites:
        print("No insertion sites found.", file=sys.stderr)
        sys.exit(1)

    # Write BED with support as score
    with open(breakpoints_bed, "w") as bed:
        for chrom, pos, strand, support in sites:
            bed.write(f"{chrom}\t{pos}\t{pos+1}\tinsertion\t{support}\t{strand}\n")

    print(f"Found {len(sites)} insertion site(s). Starting local assembly and visualisation...")

    # Prepare summary list
    summary_rows = []

    for i, (chrom, pos, strand, support) in enumerate(sites):
        site_id = f"{chrom}_{pos}_{strand}"
        site_dir = assemblies_dir / site_id
        os.makedirs(site_dir, exist_ok=True)

        read_fq = site_dir / "reads.fastq"
        extract_reads_for_site(str(align_bam), chrom, pos, args.flank, args.insert_name, str(read_fq), args.threads)

        print(f"  Assembling site {i+1}/{len(sites)}: {site_id}")
        contig_fa = assemble_and_extract_insertion_contig(str(read_fq), args.insertion, str(site_dir), args.threads)

        if contig_fa:
            # Read contig length
            contig_rec = next(SeqIO.parse(contig_fa, "fasta"))
            contig_len = len(contig_rec.seq)

            # Create visualizations
            output_prefix = str(outdir / site_id)   # e.g. results/ChrC_116331_+
            bam_out, bedgraph_out, mean_cov = create_visualizations(
                contig_fa, str(read_fq), str(site_dir), args.threads,
                args.insert_name, output_prefix=output_prefix,
                plot=not args.no_plots
            )
            summary_rows.append({
                "SiteID": site_id,
                "Chromosome": chrom,
                "Position": pos,
                "Strand": strand,
                "SupportSplitReads": support,
                "ContigLength": contig_len,
                "MeanCoverage": f"{mean_cov:.1f}"
            })
            # Copy contig to top-level for convenience
            shutil.copy(contig_fa, outdir / f"{site_id}_assembly.fa")
            print(f"    -> {outdir / f'{site_id}_assembly.fa'}")
        else:
            summary_rows.append({
                "SiteID": site_id,
                "Chromosome": chrom,
                "Position": pos,
                "Strand": strand,
                "SupportSplitReads": support,
                "ContigLength": "FAILED",
                "MeanCoverage": "FAILED"
            })
            print(f"    Assembly failed for {site_id}")

    # Write summary CSV
    fieldnames = ["SiteID", "Chromosome", "Position", "Strand", "SupportSplitReads", "ContigLength", "MeanCoverage"]
    with open(summary_csv, "w", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(summary_rows)

    print(f"\nDone. Insertion sites BED: {breakpoints_bed}")
    print(f"Assemblies and visualisation BAMs: {assemblies_dir}")
    print(f"Summary table: {summary_csv}")
    if not MATPLOTLIB_AVAILABLE:
        print("Note: matplotlib not installed – coverage plots were skipped.", file=sys.stderr)
    elif args.no_plots:
        print("Plots disabled via --no-plots.")
    else:
        print("Coverage plots saved in each site directory as coverage_plot.pdf.")


if __name__ == "__main__":
    main()
