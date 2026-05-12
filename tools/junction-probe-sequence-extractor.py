#!/usr/bin/env python3
"""
ecDNA Junction Flanking Sequence Extractor
-------------------------------------------
Reads an AmpliconArchitect SV summary file, filters for ecDNA junctions,
computes 100 bp flanking windows (150–250 bp away from each junction),
and extracts sequences from a reference FASTA using pysam.

Usage:
    python ecdna_junction_seqs.py \
        --sv_summary path/to/sv_summary.tsv \
        --fasta      path/to/reference.fa \
        --output     junction_flanking_seqs.tsv

Dependencies:
    pip install pysam pandas
    (reference FASTA must be samtools-indexed: samtools faidx reference.fa)
"""

import argparse
import pandas as pd
import pysam
from dataclasses import dataclass
from typing import Optional


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------

@dataclass
class FlankingRegion:
    """One 100 bp window flanking a junction breakpoint."""
    chrom: str
    start: int          # 1-based, always start <= end (swapped if needed for pysam)
    end: int            # 1-based
    strand: str         # '+' (forward) or '-' (reverse complement)  — set from orientation


@dataclass
class JunctionFlank:
    """Both flanking regions for a single ecDNA junction."""
    junction_id:  str
    sv_type:      str
    read_support: int
    left:         FlankingRegion
    right:        FlankingRegion


# ---------------------------------------------------------------------------
# Step 1 – parse SV summary and compute flanking coordinates
# ---------------------------------------------------------------------------

FLANK_INNER = 25   # bp from junction to the near edge of the window
FLANK_OUTER = 325   # bp from junction to the far edge  → window = 100 bp


def _make_region(chrom: str, junction_coord: int, orientation: str) -> FlankingRegion:
    """
    Compute the flanking region for one side of a junction.

    orientation '+' → head points toward junction → window is UPSTREAM of coord
                      start = coord - 250,  end = coord - 150,  strand = '+'
    orientation '-' → tail points toward junction → window is DOWNSTREAM of coord
                      start = coord + 150,  end = coord + 250,  strand = '-'

    Strand is determined solely by orientation, not by coordinate order.
    If for any reason start > end after arithmetic, positions are swapped so
    pysam always receives start <= end; strand is unaffected by the swap.
    """
    if orientation == '+':
        raw_start = junction_coord - FLANK_OUTER   # coord - 250
        raw_end   = junction_coord - FLANK_INNER   # coord - 150
        strand    = '+'
    else:  # '-'
        raw_start = junction_coord + FLANK_INNER   # coord + 150
        raw_end   = junction_coord + FLANK_OUTER   # coord + 250
        strand    = '-'

    # Guarantee start <= end (shouldn't flip with these offsets, but be safe)
    start, end = (raw_end, raw_start) if raw_start > raw_end else (raw_start, raw_end)

    return FlankingRegion(chrom=chrom, start=start, end=end, strand=strand)


def parse_sv_summary(sv_summary_path: str) -> list[JunctionFlank]:
    """
    Read the SV summary TSV, keep only ecDNA rows, and return a list of
    JunctionFlank objects with computed flanking coordinates.

    The SV summary columns used:
        chrom1, pos1           – left  breakpoint (1-based)
        chrom2, pos2           – right breakpoint (1-based)
        features               – must contain 'ecDNA' to be kept
        orientation            – two-character string, e.g. '+-', '-+', '++', '--'
    """
    df = pd.read_csv(sv_summary_path, sep='\t')

    # Filter: keep only ecDNA rows
    ecdna_df = df[df['features'].str.contains('ecDNA', case=False, na=False)].copy()

    if ecdna_df.empty:
        print("Warning: no ecDNA rows found in the SV summary file.")
        return []

    junctions: list[JunctionFlank] = []

    for idx, row in ecdna_df.iterrows():
        chrom1      = str(row['chrom1'])
        pos1        = int(row['pos1'])          # 1-based genomic coordinate
        chrom2      = str(row['chrom2'])
        pos2        = int(row['pos2'])          # 1-based genomic coordinate
        orientation = str(row['orientation'])   # e.g. '+-'
        sv_type      = str(row['sv_type'])
        read_support = int(row['read_support'])

        if len(orientation) != 2:
            print(f"  Skipping row {idx}: unexpected orientation '{orientation}'")
            continue

        left_orient  = orientation[0]   # '+' or '-'
        right_orient = orientation[1]   # '+' or '-'

        left_region  = _make_region(chrom1, pos1, left_orient)
        right_region = _make_region(chrom2, pos2, right_orient)

        junction_id = (
            f"{chrom1}:{pos1}|{chrom2}:{pos2}_{orientation}_row{idx}"
        )

        junctions.append(JunctionFlank(
            junction_id=junction_id,
            sv_type=sv_type,
            read_support=read_support,
            left=left_region,
            right=right_region,
        ))

    print(f"Parsed {len(junctions)} ecDNA junction(s).")
    return junctions


# ---------------------------------------------------------------------------
# Step 2 – extract sequences from the reference FASTA
# ---------------------------------------------------------------------------

_COMPLEMENT = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')

def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def fetch_sequence(fasta: pysam.FastaFile, region: FlankingRegion) -> str:
    """
    Extract the sequence for a FlankingRegion.
    pysam.fetch uses 0-based half-open coordinates: pass start-1, end.
    Reverse-complement when strand is '-'.
    """
    seq = fasta.fetch(region.chrom, region.start - 1, region.end)
    if region.strand == '-':
        seq = reverse_complement(seq)
    return seq.upper()


def extract_junction_sequences(
    junctions: list[JunctionFlank],
    fasta_path: str,
) -> list[dict]:
    """
    For every junction extract left and right flanking sequences.
    Returns one dict per side (LEFT/RIGHT) in long format:
        junction_id, side, chrom, start, end, strand, sequence
    strand is '+' for forward, '-' for reverse-complemented regions.
    """
    rows = []
    with pysam.FastaFile(fasta_path) as fasta:
        for junc in junctions:
            for side, reg in [('LEFT', junc.left), ('RIGHT', junc.right)]:
                seq    = fetch_sequence(fasta, reg)
                rows.append({
                    'junction_id':  junc.junction_id,
                    'sv_type':      junc.sv_type,
                    'read_support': junc.read_support,
                    'side':         side,
                    'chrom':        reg.chrom,
                    'start':        reg.start,
                    'end':          reg.end,
                    'strand':       reg.strand,
                    'sequence':     seq,
                })
    return rows


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------

def write_csv(rows: list[dict], output_path: str) -> None:
    """Write results to a comma-separated file with the standard column order."""
    cols = ['junction_id', 'sv_type', 'read_support', 'side', 'chrom', 'start', 'end', 'strand', 'sequence']
    df = pd.DataFrame(rows, columns=cols)
    df.to_csv(output_path, index=False)
    print(f"Table written to {output_path}  ({len(df)} rows)")


def build_coord_rows(junctions: list[JunctionFlank]) -> list[dict]:
    """Return coordinate-only rows (no sequence) for a dry-run preview."""
    rows = []
    for junc in junctions:
        for side, reg in [('LEFT', junc.left), ('RIGHT', junc.right)]:
            rows.append({
                'junction_id':  junc.junction_id,
                'sv_type':      junc.sv_type,
                'read_support': junc.read_support,
                'side':         side,
                'chrom':        reg.chrom,
                'start':        reg.start,
                'end':          reg.end,
                'strand':       reg.strand,
                'sequence':     '',
            })
    return rows


def print_coordinate_summary(junctions: list[JunctionFlank]) -> None:
    """Pretty-print the computed flanking coordinates (no FASTA required)."""
    rows = build_coord_rows(junctions)
    cols = ['junction_id', 'sv_type', 'read_support', 'side', 'chrom', 'start', 'end', 'strand']
    df = pd.DataFrame(rows, columns=cols)
    print(f"\n{df.to_string(index=False)}\n")


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Extract 100 bp flanking sequences (150–250 bp from junction) for ecDNA junctions."
    )
    parser.add_argument('--sv_summary', required=True,
                        help='Path to AmpliconArchitect SV summary TSV file')
    parser.add_argument('--fasta',      required=False, default=None,
                        help='Path to samtools-indexed reference FASTA (.fa / .fasta). '
                             'If omitted, only coordinates are printed.')
    parser.add_argument('--output',     required=False, default='junction_flanking_seqs.csv',
                        help='Output CSV file path (default: junction_flanking_seqs.csv)')
    args = parser.parse_args()

    # 1. Parse SV summary → compute flanking coordinates
    junctions = parse_sv_summary(args.sv_summary)

    if not junctions:
        return

    print_coordinate_summary(junctions)

    # 2. Extract sequences (optional – requires FASTA)
    if args.fasta:
        results = extract_junction_sequences(junctions, args.fasta)
        write_csv(results, args.output)
    else:
        print("No --fasta provided; writing coordinates-only TSV (no sequence column).\n"
              "Re-run with --fasta <reference.fa> to include sequences.")
        coord_rows = build_coord_rows(junctions)
        write_csv(coord_rows, args.output)


if __name__ == '__main__':
    main()