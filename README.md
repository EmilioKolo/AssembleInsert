# AssembleInsert

Wrapper tool to assemble an insertion into a genome

# Requirements

Python libraries
* Biopython
* Pysam
* Matplotlib

External tools
* Minimap2
* Samtools
* Flye

# Usage example

```bash
python find_insertion_sites.py \\
    --genome reference_sequence.fasta \\
    --insertion insert_sequence.fasta \\
    --outdir results/ \\
    [--insert-name INSERT] \\
    [--flank 50000] \\
    [--threads 8] \\
    [--min-support 3] \\
    reads_1.fastq.gz [reads_2.fastq.gz]
```

# Functionality

## Main script: find_insertion_sites.py
Identifies and assembles insertion sites from ONT long reads

The script takes:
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
