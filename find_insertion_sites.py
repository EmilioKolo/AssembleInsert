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
  5. Outputs the assembled contig containing the insertion for each site,
     together with a BED file summarising all found insertion loci.

Requirements (must be in $PATH):
    minimap2, samtools, flye
    Python packages: pysam, BioPython
"""

import argparse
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


def check_tools():
    """Verify that required external tools are available."""
    required = ["minimap2", "samtools", "flye"]
    missing = [tool for tool in required if shutil.which(tool) is None]
    if missing:
        sys.exit(f"Missing required tools: {', '.join(missing)}. Please install them and ensure they are in $PATH.")


def build_hybrid_reference(genome_fa: str, insertion_fa: str, insert_name: str, out_fa: str):
    """Concatenate genome and insertion into a single FASTA file."""
    records = list(SeqIO.parse(genome_fa, "fasta"))
    # Read insertion sequence (assume single record, take first)
    ins_records = list(SeqIO.parse(insertion_fa, "fasta"))
    if not ins_records:
        sys.exit("No records found in insertion FASTA.")
    ins_seq = ins_records[0].seq
    # Create a new record with the desired header
    insert_rec = SeqRecord(ins_seq, id=insert_name, description="")
    records.append(insert_rec)
    SeqIO.write(records, out_fa, "fasta")
    # Index the hybrid reference with samtools for later random access
    subprocess.run(["samtools", "faidx", out_fa], check=True)


def minimap2_index(ref_fa: str):
    """Build a minimap2 index for the reference."""
    subprocess.run(["minimap2", "-d", f"{ref_fa}.mmi", ref_fa], check=True, stderr=subprocess.DEVNULL)


def concatenate_and_map(fastq_files: list, hybrid_fa: str, threads: int, out_bam: str):
    """
    Concatenate all input FASTQ (handling gzip) and map to the hybrid reference.
    Produces a sorted BAM file.
    """
    # Build minimap2 index if not present
    mmi = f"{hybrid_fa}.mmi"
    if not os.path.exists(mmi):
        minimap2_index(hybrid_fa)

    # Pipeline: cat (with gzip detection) -> minimap2 -> samtools sort
    # We'll use pure Python to write to minimap2's stdin
    def open_fastq_generator(files):
        for fpath in files:
            if fpath.endswith(".gz"):
                with gzip.open(fpath, "rb") as fh:
                    yield from fh
            else:
                with open(fpath, "rb") as fh:
                    yield from fh

    # minimap2 -a sends SAM to stdout; we pipe to samtools view -bS, then samtools sort
    minimap_cmd = ["minimap2", "-t", str(threads), "-ax", "map-ont", mmi, "-"]
    view_cmd = ["samtools", "view", "-@", str(threads), "-bS", "-"]
    sort_cmd = ["samtools", "sort", "-@", str(threads), "-o", out_bam, "-"]

    # Start the whole pipeline
    minimap_proc = subprocess.Popen(minimap_cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE)
    view_proc = subprocess.Popen(view_cmd, stdin=minimap_proc.stdout, stdout=subprocess.PIPE)
    sort_proc = subprocess.Popen(sort_cmd, stdin=view_proc.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    # Close unnecessary pipe ends in the parent
    minimap_proc.stdout.close()
    view_proc.stdout.close()

    # Feed FASTQ data into minimap
    try:
        for chunk in open_fastq_generator(fastq_files):
            minimap_proc.stdin.write(chunk)
    except BrokenPipeError:
        pass
    finally:
        minimap_proc.stdin.close()

    # Wait for processes to finish and check errors
    minimap_proc.wait()
    view_proc.wait()
    sort_out, sort_err = sort_proc.communicate()  # capture any stderr

    if sort_proc.returncode != 0:
        sys.exit(f"samtools sort failed: {sort_err.decode()}")

    # Index the final BAM
    subprocess.run(["samtools", "index", out_bam], check=True)


def find_breakpoints(bam_path: str, insert_name: str, min_support: int, cluster_window: int):
    """
    Parse alignments to find chimeric reads that span genome <-> insertion.
    Return a list of (chrom, pos, strand) after clustering.
    """
    samfile = pysam.AlignmentFile(bam_path, "rb")
    # Collect all breakpoints: (genomic_chrom, genomic_pos, strand)
    junctions = []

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
            sa_chr = fields[0]
            sa_pos = int(fields[1])
            sa_strand = fields[2]

            # Primary on insertion, supplementary on genome
            if chrom_prim == insert_name and sa_chr != insert_name:
                genome_chr = sa_chr
                genome_pos = sa_pos
                genome_strand = sa_strand
                junctions.append((genome_chr, genome_pos, genome_strand))
            # Primary on genome, supplementary on insertion
            elif sa_chr == insert_name and chrom_prim != insert_name:
                genome_chr = chrom_prim
                genome_pos = read.reference_start
                genome_strand = "-" if read.is_reverse else "+"
                junctions.append((genome_chr, genome_pos, genome_strand))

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
        # Single-pass clustering
        curr = [positions[0]]
        for p in positions[1:]:
            if p - curr[-1] <= cluster_window:
                curr.append(p)
            else:
                if len(curr) >= min_support:
                    median_pos = int(sorted(curr)[len(curr) // 2])
                    insertion_sites.append((chrom, median_pos, strand))
                curr = [p]
        if len(curr) >= min_support:
            median_pos = int(sorted(curr)[len(curr) // 2])
            insertion_sites.append((chrom, median_pos, strand))

    return insertion_sites


def extract_reads_for_site(bam_path: str, chrom: str, pos: int, flank: int,
                           insert_name: str, out_fastq: str, threads: int):
    """
    Extract all reads mapping to the genomic window [pos-flank, pos+flank] plus
    all reads mapping to the insertion contig. Write them to out_fastq.
    """
    samfile = pysam.AlignmentFile(bam_path, "rb")
    # Collect unique read names (to avoid duplicates)
    read_names = set()
    region = f"{chrom}:{max(0, pos - flank)}-{pos + flank}"

    # Fetch from genomic window
    for read in samfile.fetch(region=region):
        read_names.add(read.query_name)
    # Fetch from insertion contig
    for read in samfile.fetch(insert_name):
        read_names.add(read.query_name)

    # Implement a two-pass approach: first scan with filter.
    read_seqs = {}
    for read in samfile.fetch():
        if read.query_name in read_names:
            if read.query_name not in read_seqs:
                seq = read.query_sequence
                qual = read.query_qualities
                if seq is not None and qual is not None:
                    read_seqs[read.query_name] = (seq, qual)
    samfile.close()

    # Write FASTQ
    with open(out_fastq, "w") as fq:
        for name, (seq, qual) in read_seqs.items():
            fq.write(f"@{name}\n{seq}\n+\n{''.join(chr(q + 33) for q in qual)}\n")


def assemble_and_extract_insertion_contig(read_fastq: str, insertion_fa: str, out_dir: str, threads: int) -> str | None:
    """Run Flye, align insertion to assembly, return contig FASTA without indexing BAM."""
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

    # Align insertion to assembly, directly get contig names from SAM output (text)
    align_proc = subprocess.run(
        ["minimap2", "-t", str(threads), "-a", assembly_fa, insertion_fa],
        capture_output=True, text=True, check=True
    )
    contig_hits = set()
    for line in align_proc.stdout.splitlines():
        if line.startswith("@"):
            continue
        cols = line.split("\t")
        if len(cols) >= 3 and cols[2] != "*":  # RNAME is not '*'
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
    parser.add_argument("fastq", nargs="+", help="One or more FASTQ files (gzipped allowed).")
    args = parser.parse_args()

    check_tools()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Paths for intermediate files inside outdir
    hybrid_fa = outdir / "hybrid_ref.fa"
    align_bam = outdir / "aligned.bam"
    breakpoints_bed = outdir / "insertion_sites.bed"
    assemblies_dir = outdir / "assemblies"

    print("Building hybrid reference...")
    build_hybrid_reference(args.genome, args.insertion, args.insert_name, str(hybrid_fa))

    print("Mapping reads to hybrid reference...")
    concatenate_and_map(args.fastq, str(hybrid_fa), args.threads, str(align_bam))

    print("Finding insertion breakpoints...")
    sites = find_breakpoints(str(align_bam), args.insert_name, args.min_support, args.cluster_window)

    if not sites:
        print("No insertion sites found.", file=sys.stderr)
        sys.exit(1)

    # Write BED file
    with open(breakpoints_bed, "w") as bed:
        for chrom, pos, strand in sites:
            bed.write(f"{chrom}\t{pos}\t{pos+1}\tinsertion\t1\t{strand}\n")

    print(f"Found {len(sites)} insertion site(s). Starting local assembly for each...")

    for i, (chrom, pos, strand) in enumerate(sites):
        site_id = f"{chrom}_{pos}_{strand}"
        site_dir = assemblies_dir / site_id
        os.makedirs(site_dir, exist_ok=True)
        read_fq = site_dir / "reads.fastq"
        extract_reads_for_site(str(align_bam), chrom, pos, args.flank, args.insert_name, str(read_fq), args.threads)
        print(f"  Assembling site {i+1}/{len(sites)}: {site_id}")
        final_contig = assemble_and_extract_insertion_contig(str(read_fq), args.insertion, str(site_dir), args.threads)
        if final_contig:
            # Copy to a nicely named file in the top-level output
            out_fa = outdir / f"{site_id}_assembly.fa"
            shutil.copy(final_contig, out_fa)
            print(f"    -> {out_fa}")
        else:
            print(f"    Assembly failed for {site_id}")

    print(f"Done. Insertion sites BED: {breakpoints_bed}")
    print(f"Assemblies: {assemblies_dir}")


if __name__ == "__main__":
    main()