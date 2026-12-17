#!/usr/bin/env python3
"""
annotate_asv_table.py - merge the taxonomy sources into one annotated ASV table.

Output column order:
  ASV
  | primary taxonomy (kraken2 or dada2):
      domain  phylum  class  order  family  genus  species
  | vsearch taxonomy (higher-resolution, separate column set):
      vsearch_domain  ...  vsearch_species
      vsearch_identity  vsearch_top_hit  vsearch_n_hits
  | per-sample read counts: s1  s2  s3  ...
  | total

This produces asv_table_annotated.tsv alongside the original asv_table.tsv

"""

import argparse
import os
import sys

import pandas as pd


TAX_RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--asv_table",       required=True,
                   help="asv_table.tsv from DADA2 (ASV × samples, counts)")
    p.add_argument("--primary_taxonomy", required=True,
                   help="Taxonomy TSV from kraken2 or dada2 rule")
    p.add_argument("--vsearch_taxonomy", default=None,
                   help="Taxonomy TSV from vsearch_species rule (optional; "
                        "omit when vsearch was not run)")
    p.add_argument("--output",           required=True,
                   help="Output annotated TSV path")
    p.add_argument("--method",           default="kraken2",
                   help="'kraken2' or 'dada2' — used for primary column prefix")
    return p.parse_args()


def log(msg):
    print(f"[annotate_asv_table] {msg}", flush=True)


def normalise_asv_col(df, name="input"):
    """Rename whatever the ASV ID column is called to 'ASV' (string)."""
    candidates = [c for c in df.columns
                  if c.upper() in ("ASV", "ASVID", "ASV_ID", "#OTU ID", "SEQUENCE")]
    if candidates:
        df = df.rename(columns={candidates[0]: "ASV"})
    else:
        df = df.rename(columns={df.columns[0]: "ASV"})
    df["ASV"] = df["ASV"].astype(str)
    return df


# other names tools use for the ranks
RANK_ALIASES = {"domain": ("domain", "kingdom")}

# strings that mean "no call"
_NO_CALL = {"", "na", "nan", "none", "unclassified", "unassigned", "unknown"}


def is_called(series):
    """Boolean mask: True where a taxonomy value is a real assignment.

    Missing values and placeholder strings such as 'Unclassified' (written by
    assign_dada2_taxonomy.R) are not calls.
    """
    s = series.astype("string").str.strip().str.lower()
    return s.notna() & ~s.isin(_NO_CALL)


def _rank_of(col):
    """Return the canonical rank a column name refers to, or None."""
    col_lower = col.lower()
    if col_lower in ("asv", "asvid", "asv_id"):
        return None
    for rank in TAX_RANKS:
        if any(alias in col_lower for alias in RANK_ALIASES.get(rank, (rank,))):
            return rank
    return None


def normalise_tax_columns(df, prefix=""):
    """
    Rename taxonomy rank columns to a consistent set (Kingdom -> domain).

    If several columns refer to the same rank (e.g. DADA2's Species_exact and
    Species_naiveBayes), exactly one is kept under the canonical name: the
    one with 'exact' in its name if any, otherwise the first. The others are
    dropped rather than left as duplicate column names.
    """
    by_rank = {}
    for col in df.columns:
        rank = _rank_of(col)
        if rank:
            by_rank.setdefault(rank, []).append(col)

    col_map, drop = {}, []
    for rank, cols in by_rank.items():
        cols_sorted = sorted(cols, key=lambda c: 0 if "exact" in c.lower() else 1)
        col_map[cols_sorted[0]] = f"{prefix}{rank}" if prefix else rank
        drop.extend(cols_sorted[1:])
    return df.drop(columns=drop).rename(columns=col_map)


def main():
    args = parse_args()

    for path, name in [
        (args.asv_table,        "asv_table"),
        (args.primary_taxonomy, "primary_taxonomy"),
        (args.vsearch_taxonomy, "vsearch_taxonomy"),
    ]:
        if path is None:
            continue
        if not os.path.exists(path):
            sys.exit(f"ERROR: {name} not found: {path}")

    log("Loading ASV count table...")
    counts = pd.read_csv(args.asv_table, sep="\t", dtype=str)
    counts = normalise_asv_col(counts, "asv_table")
    sample_cols = [c for c in counts.columns if c != "ASV"]
    for col in sample_cols:
        counts[col] = pd.to_numeric(counts[col], errors="coerce").fillna(0).astype(int)
    counts["total"] = counts[sample_cols].sum(axis=1)
    log(f"  {len(counts):,} ASVs × {len(sample_cols)} samples")

    log(f"Loading primary taxonomy ({args.method})...")
    primary = pd.read_csv(args.primary_taxonomy, sep="\t", dtype=str)
    primary = normalise_asv_col(primary, "primary_taxonomy")
    primary = normalise_tax_columns(primary, prefix="")
    keep_primary = ["ASV"] + [r for r in TAX_RANKS if r in primary.columns]
    primary = primary[keep_primary]
    log(f"  {len(primary):,} rows | ranks found: "
        f"{[r for r in TAX_RANKS if r in primary.columns]}")

    vsearch = None
    if args.vsearch_taxonomy:
        log("Loading vsearch taxonomy...")
        vsearch = pd.read_csv(args.vsearch_taxonomy, sep="\t", dtype=str)
        vsearch = normalise_asv_col(vsearch, "vsearch_taxonomy")
        vsearch_cols = ["ASV"] + [c for c in vsearch.columns if c.startswith("vsearch_")]
        vsearch = vsearch[vsearch_cols]
        log(f"  {len(vsearch):,} rows | columns: {vsearch_cols[1:]}")
    else:
        log("No vsearch taxonomy supplied (run with --vsearch to add it).")

    # order: primary taxonomy, vsearch taxonomy, sample counts, total
    log("Merging tables...")
    merged = counts[["ASV"]].copy()

    merged = merged.merge(primary, on="ASV", how="left")

    if vsearch is not None:
        merged = merged.merge(vsearch, on="ASV", how="left")

    merged = merged.merge(counts[["ASV"] + sample_cols + ["total"]], on="ASV", how="left")

    merged["total"] = pd.to_numeric(merged["total"], errors="coerce").fillna(0)
    merged = merged.sort_values("total", ascending=False).reset_index(drop=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    merged.to_csv(args.output, sep="\t", index=False)

    log(f"Annotated table: {len(merged):,} ASVs × {len(merged.columns)} columns")
    log("Column order: ASV | primary taxonomy | "
        + ("vsearch taxonomy | " if vsearch is not None else "")
        + "sample counts | total")

    # species call rate. Duplicate column names make merged[col] a DataFrame, so take the first match
    for col, label in [("species", "Primary species"), ("vsearch_species", "Vsearch species")]:
        if col in merged.columns:
            sub = merged[col]
            if isinstance(sub, pd.DataFrame):
                sub = sub.iloc[:, 0]
            n = int(is_called(sub).sum())
            log(f"  {label}: {n:,} / {len(merged):,} ASVs "
                f"({100*n/max(len(merged),1):.1f}%)")

    log(f"Output: {args.output}")


if __name__ == "__main__":
    main()
