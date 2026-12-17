#!/usr/bin/env python3
"""
extract_discarded_reads.py - recover the reads DADA2 filterAndTrim threw away.

filterAndTrim only writes the reads that pass, so discarded = trimmed reads
minus the IDs found in the filtered FASTQs. Writes one FASTA per sample, then
merges them into a single FASTA for Kraken2.
"""

import argparse
import gzip
import os
import sys
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--trimmed_dir",  required=True,
                   help="Directory containing cutadapt-trimmed FASTQs")
    p.add_argument("--filtered_dir", required=True,
                   help="Directory containing DADA2 filterAndTrim output FASTQs")
    p.add_argument("--output_fasta", required=True,
                   help="Output merged FASTA of all discarded reads")
    p.add_argument("--read1_suffix", default="_R1.fastq.gz",
                   help="Suffix of the cutadapt-trimmed R1 files")
    p.add_argument("--filtered_suffix", default="_F_filt.fastq.gz",
                   help="Suffix of DADA2 filterAndTrim forward output files "
                        "(run_dada2.R writes <sample>_F_filt.fastq.gz)")
    p.add_argument("--samples",      nargs="+", required=True,
                   help="Sample names to process")
    return p.parse_args()


def read_ids_in_fastq(fastq_path):
    """Return set of read IDs present in a FASTQ (gzipped or plain)."""
    ids = set()
    if not os.path.exists(fastq_path):
        return ids
    opener = gzip.open if str(fastq_path).endswith(".gz") else open
    with opener(fastq_path, "rt") as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            fh.readline()   # seq
            fh.readline()   # +
            fh.readline()   # qual
            rid = header.strip().lstrip("@").split()[0]
            ids.add(rid)
    return ids


def extract_discarded(trimmed_fastq, passing_ids, out_fh, sample):
    """Write reads from trimmed_fastq NOT in passing_ids to out_fh as FASTA."""
    n_total    = 0
    n_written  = 0
    opener = gzip.open if str(trimmed_fastq).endswith(".gz") else open
    with opener(trimmed_fastq, "rt") as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            seq  = fh.readline().strip()
            fh.readline()   # +
            fh.readline()   # qual
            n_total += 1
            rid = header.strip().lstrip("@").split()[0]
            if rid not in passing_ids:
                out_fh.write(f">{sample}|{rid}\n{seq}\n")
                n_written += 1
    return n_total, n_written


def main():
    args = parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.output_fasta)), exist_ok=True)

    total_trimmed   = 0
    total_passing   = 0
    total_discarded = 0
    n_filtered_found = 0

    with open(args.output_fasta, "w") as out_fh:
        for sample in args.samples:
            trimmed_r1  = os.path.join(args.trimmed_dir,  f"{sample}{args.read1_suffix}")
            filtered_r1 = os.path.join(args.filtered_dir, f"{sample}{args.filtered_suffix}")

            if not os.path.exists(trimmed_r1):
                print(f"[extract_discarded] WARNING: trimmed R1 not found for {sample}, skipping",
                      flush=True)
                continue

            if os.path.exists(filtered_r1):
                n_filtered_found += 1
            else:
                # dada2 writes nothing if every read fails the filter, so this can be legit
                print(f"[extract_discarded] WARNING: no filtered file for {sample} "
                      f"({os.path.basename(filtered_r1)}); treating all its reads as discarded",
                      flush=True)
            passing_ids = read_ids_in_fastq(filtered_r1)
            n_trim, n_disc = extract_discarded(trimmed_r1, passing_ids, out_fh, sample)

            n_pass = n_trim - n_disc
            total_trimmed   += n_trim
            total_passing   += n_pass
            total_discarded += n_disc
            pct = 100.0 * n_disc / n_trim if n_trim > 0 else 0
            print(f"[extract_discarded] {sample}: {n_trim:,} trimmed | "
                  f"{n_pass:,} passed DADA2 | {n_disc:,} discarded ({pct:.1f}%)",
                  flush=True)

    if args.samples and n_filtered_found == 0:
        # a wrong filename pattern would make every read look discarded
        sys.exit(
            f"[extract_discarded] ERROR: none of the {len(args.samples)} filtered files "
            f"were found in {args.filtered_dir} (expected <sample>{args.filtered_suffix}). "
            "Refusing to report all reads as discarded."
        )

    print(f"\n[extract_discarded] Total: {total_trimmed:,} trimmed reads | "
          f"{total_discarded:,} discarded ({100*total_discarded/max(total_trimmed,1):.1f}%)",
          flush=True)
    print(f"[extract_discarded] Discarded FASTA: {args.output_fasta}", flush=True)


if __name__ == "__main__":
    main()
