# ecDNA-utils

Tools to help with ecDNA related research

## ecDNA Junction Flanking Sequence Extractor

---

Reads an AmpliconArchitect SV summary file, filters for ecDNA junctions, computes 100 bp flanking windows (150–250 bp away from each junction), and extracts sequences from a reference FASTA using pysam.

Usage:

    python ecdna_junction_seqs.py \

    --sv_summary path/to/sv_summary.tsv \

    --fasta      path/to/reference.fa \

    --output     junction_flanking_seqs.tsv
