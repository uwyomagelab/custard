#!/usr/bin/env python3
"""
aggregate_ko_pathways.py - sum per-ASV KO scores into KEGG pathways.

Per-sample KO abundance is (samples x ASVs) . (ASVs x KOs), same weighting as
infer_kos/ko_pca. Each KO is mapped to its pathways with data/ko_pathway_map.tsv
(pulled once from the KEGG REST API) and summed per pathway. A KO in several
pathways counts in full toward each one, like PICRUSt2/HUMAnN do.

Writes pathway_abundance.tsv (samples x named pathways).
"""

import argparse
import sys

import pandas as pd


def log(msg):
    print(f"[aggregate_ko_pathways] {msg}", flush=True)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--asv_table", required=True)
    p.add_argument("--ko_table", required=True)
    p.add_argument("--ko_pathway_map", required=True)
    p.add_argument("--output", required=True)
    return p.parse_args()


def main():
    args = parse_args()

    asv_table = pd.read_csv(args.asv_table, sep="\t", index_col=0)
    ko_table = pd.read_csv(args.ko_table, sep="\t", index_col=0)

    common_asvs = asv_table.index.intersection(ko_table.index)
    if len(common_asvs) == 0:
        sys.exit(
            "ERROR: no ASVs shared between asv_table and ko_table. "
            "Check that ASV IDs match in both files."
        )
    asv_table = asv_table.loc[common_asvs]
    ko_table = ko_table.loc[common_asvs]

    log(f"Computing per-sample KO abundance ({len(asv_table.columns)} samples "
        f"x {len(ko_table.columns)} KOs)...")
    ko_abundance = asv_table.T.dot(ko_table)

    log("Loading KO -> pathway map...")
    ko_map = pd.read_csv(args.ko_pathway_map, sep="\t")
    # a KO can sit in several pathways, keep all pairs
    ko_map = ko_map[ko_map["ko"].isin(ko_abundance.columns)]
    if ko_map.empty:
        sys.exit(
            "ERROR: none of the predicted KOs matched the ko_pathway_map "
            "reference. Check --ko_pathway_map points at data/ko_pathway_map.tsv."
        )
    log(f"  {ko_map['ko'].nunique():,} / {ko_abundance.shape[1]:,} predicted "
        f"KOs map to a named pathway ({ko_map['pathway_id'].nunique():,} pathways)")

    # id + name in the label so pathways with the same name dont collide
    ko_map["label"] = ko_map["pathway_id"] + ": " + ko_map["pathway_name"]

    pathway_abundance = pd.DataFrame(
        0.0, index=ko_abundance.index, columns=sorted(ko_map["label"].unique())
    )
    for label, grp in ko_map.groupby("label"):
        kos_in_pathway = grp["ko"].tolist()
        pathway_abundance[label] = ko_abundance[kos_in_pathway].sum(axis=1)

    # drop pathways that are zero everywhere
    pathway_abundance = pathway_abundance.loc[:, (pathway_abundance > 0).any(axis=0)]
    log(f"  {pathway_abundance.shape[1]:,} pathways with nonzero abundance "
        f"in at least one sample")

    pathway_abundance.index.name = "Sample"
    pathway_abundance.to_csv(args.output, sep="\t")
    log(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
