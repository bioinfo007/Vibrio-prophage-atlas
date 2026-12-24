#!/usr/bin/env python3
"""
Prophage vs Host GC Calculator

This script calculates absolute GC content for prophages and their host genomes.
It iterates over all prophage FASTA files (.fna/.fasta) in a directory.

Usage:
    python prophage_weighted_gc.py -g <genomes_folder> -p <prophages_folder> -m <map_file.csv> -o <output.csv>

Arguments:
    -g / --genomes     : Path to folder containing host genome FASTA files (one genome per file, named by genome_id)
    -p / --prophages   : Path to folder containing prophage FASTA files (.fna/.fasta)
    -m / --map         : CSV mapping file of biosample_id -> genome_id
                          Columns: biosample_id, genome_id
    -o / --output      : Output CSV file to save results

Output CSV columns:
    prophage_id, biosample_id, genome_id, prophage_gc, host_gc
    Author: AQIB JAVAID
"""

import argparse
import pandas as pd
from Bio import SeqIO
import os
import glob

# ------------------------- Functions -------------------------
def weighted_gc(fasta_file, min_contig_len=10000):
    """Calculate weighted GC of contigs >= min_contig_len in a genome FASTA"""
    total_gc = 0
    total_len = 0
    for record in SeqIO.parse(fasta_file, "fasta"):
        seq_len = len(record.seq)
        if seq_len >= min_contig_len:
            seq = record.seq.upper()
            gc = seq.count("G") + seq.count("C")
            total_gc += gc
            total_len += seq_len
    if total_len == 0:
        return None
    return total_gc / total_len * 100

def prophage_gc(seq):
    """Calculate GC content of a single prophage sequence"""
    seq = seq.upper()
    return (seq.count("G") + seq.count("C")) / len(seq) * 100

# ------------------------- Main -------------------------
def main():
    parser = argparse.ArgumentParser(description="Calculate prophage and host GC content")
    parser.add_argument("-g", "--genomes", required=True, help="Path to genome FASTA folder")
    parser.add_argument("-p", "--prophages", required=True, help="Path to folder containing prophage FASTA files")
    parser.add_argument("-m", "--map", required=True, help="CSV mapping file (biosample_id -> genome_id)")
    parser.add_argument("-o", "--output", required=True, help="Output CSV file path")
    args = parser.parse_args()

    # Load mapping file
    map_df = pd.read_csv(args.map)
    map_dict = dict(zip(map_df['biosample_id'], map_df['genome_id']))

    # Cache host GC to avoid recomputation
    host_gc_cache = {}

    results = []

    # Iterate over all prophage files
    prophage_files = glob.glob(os.path.join(args.prophages, "*.fna")) + \
                      glob.glob(os.path.join(args.prophages, "*.fasta")) + \
                      glob.glob(os.path.join(args.prophages, "*.fa"))

    if not prophage_files:
        print(f"No prophage FASTA files found in {args.prophages}")
        return

    for pf in prophage_files:
        for record in SeqIO.parse(pf, "fasta"):
            header = record.id
            # Extract biosample_id from header
            try:
                biosample_id = header.split('_')[0]  # e.g., 'SAMD00000344_1'
            except IndexError:
                print(f"Warning: Could not parse biosample_id from header {header}")
                continue

            # Map to genome_id
            genome_id = map_dict.get(biosample_id)
            if genome_id is None:
                print(f"Warning: No genome mapping found for biosample {biosample_id}")
                continue

            # Calculate prophage GC
            phage_gc = prophage_gc(record.seq)

            # Calculate host GC (weighted, cached)
            if genome_id not in host_gc_cache:
                genome_fasta = None
                # Try .fna first, then .fasta
                for ext in [".fna", ".fasta", ".fa"]:
                    path = os.path.join(args.genomes, f"{genome_id}{ext}")
                    if os.path.exists(path):
                        genome_fasta = path
                        break
                if genome_fasta is None:
                    print(f"Warning: Genome FASTA not found for {genome_id}")
                    host_gc_cache[genome_id] = None
                else:
                    host_gc_cache[genome_id] = weighted_gc(genome_fasta)

            host_gc = host_gc_cache[genome_id]

            results.append({
                "prophage_id": header,
                "biosample_id": biosample_id,
                "genome_id": genome_id,
                "prophage_gc": phage_gc,
                "host_gc": host_gc
            })

    # Save to CSV
    results_df = pd.DataFrame(results)
    results_df.to_csv(args.output, index=False)
    print(f"Done. Results saved to {args.output}")

if __name__ == "__main__":
    main()
