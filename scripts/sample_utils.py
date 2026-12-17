"""Sample discovery and metadata matching.

Samples always come from the FASTQ files (every R1 with an R2). Metadata only
adds labels like Group, it never adds or drops samples. IDs in the sheet are
matched loosely so nobody has to rename files:
  1. exact file prefix                 (001_S1)
  2. a full R1/R2 file name            (001_S1_L001_R1_001.fastq.gz)
  3. prefix without the _S<n> tag      (001 -> 001_S1), only if unambiguous
Samples missing from the sheet are labelled "Unassigned"; sheet rows with no
FASTQs are reported and ignored.
"""

import os
import re

import pandas as pd

FASTQ_EXTS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
UNASSIGNED = "Unassigned"

# accepted spellings of the sample ID header (lower-cased, no spaces/_/-/leading #)
_ID_HEADERS = {"sampleid", "sample", "samplename", "id", "name"}
_S_TAG = re.compile(r"_S\d+$")


def _strip_fastq_ext(name):
    for ext in FASTQ_EXTS:
        if name.endswith(ext):
            return name[: -len(ext)]
    return name


def discover_samples(input_dir, r1_suffix, r2_suffix):
    """Return (samples, warnings) from the FASTQ files in input_dir.

    A sample is the file prefix before r1_suffix; it is kept only if the
    matching R2 file exists. Result is sorted for reproducibility.
    """
    files = set(os.listdir(input_dir))
    samples, warnings = [], []
    for f in sorted(files):
        if not f.endswith(r1_suffix):
            continue
        s = f[: -len(r1_suffix)]
        if (s + r2_suffix) in files:
            samples.append(s)
        else:
            warnings.append(f"{f} has no matching R2 file ({s + r2_suffix}); skipped.")
    return samples, warnings


def _canonical_header(h):
    return re.sub(r"[\s_\-]", "", str(h).lstrip("#").strip().lower())


def read_metadata(path):
    """Read a metadata table (tab- or comma-separated) into a DataFrame.

    Returns a frame whose first column is named 'SampleID'. Raises ValueError
    with a plain-language message if the file is unusable.
    """
    if not os.path.isfile(path):
        raise ValueError(f"Metadata file not found: {path}")

    # utf-8-sig strips the Excel BOM, sep=None guesses tab vs comma
    try:
        df = pd.read_csv(path, sep=None, engine="python", dtype=str,
                         encoding="utf-8-sig", comment=None, skip_blank_lines=True)
    except Exception as e:  # pandas raises several types here
        raise ValueError(f"Could not read metadata file {path}: {e}")

    df.columns = [str(c).strip().lstrip("#").strip() for c in df.columns]
    if df.shape[0] == 0:
        raise ValueError("Metadata file has no sample rows.")

    id_col = next((c for c in df.columns if _canonical_header(c) in _ID_HEADERS), None)
    if id_col is None:
        raise ValueError(
            "Metadata file needs a 'SampleID' column (found columns: "
            + ", ".join(df.columns) + ")."
        )
    df = df.rename(columns={id_col: "SampleID"})
    df = df[["SampleID"] + [c for c in df.columns if c != "SampleID"]]

    group_col = next((c for c in df.columns if _canonical_header(c) == "group"), None)
    if group_col is None:
        raise ValueError(
            "Metadata file needs a 'Group' column (found columns: "
            + ", ".join(df.columns) + ")."
        )
    df = df.rename(columns={group_col: "Group"})

    for c in df.columns:
        df[c] = df[c].fillna("").astype(str).str.strip()
    df = df[df["SampleID"] != ""]
    if df["SampleID"].duplicated().any():
        dups = sorted(df.loc[df["SampleID"].duplicated(), "SampleID"].unique())
        raise ValueError("Duplicate SampleID(s) in metadata: " + ", ".join(dups))
    return df


def _match_one(meta_id, samples, by_notag):
    """Map one metadata ID to a FASTQ sample prefix, or None."""
    sset = set(samples)
    if meta_id in sset:
        return meta_id
    # file name pasted into the sheet
    stem = _strip_fastq_ext(meta_id)
    for cand in (stem, re.sub(r"_L\d{3}_R[12]_001$|_R?[12]_001$|_R[12]$|_[12]$", "", stem)):
        if cand in sset:
            return cand
    # _S<n> tag missing from the sheet
    for cand in (meta_id, stem):
        hits = by_notag.get(cand, [])
        if len(hits) == 1:
            return hits[0]
    return None


def resolve_metadata(path, samples):
    """Match metadata rows to FASTQ samples.

    Returns (resolved_df, messages) where resolved_df has one row per FASTQ
    sample (index-order = samples), columns SampleID, Group, ... and
    messages is a list of human-readable warnings.

    Raises ValueError if the file is unusable or nothing matches at all.
    """
    df = read_metadata(path)

    by_notag = {}
    for s in samples:
        by_notag.setdefault(_S_TAG.sub("", s), []).append(s)

    mapping, unmatched, collisions = {}, [], []
    for _, row in df.iterrows():
        target = _match_one(row["SampleID"], samples, by_notag)
        if target is None:
            unmatched.append(row["SampleID"])
        elif target in mapping:
            collisions.append(row["SampleID"])
        else:
            mapping[target] = row

    if not mapping:
        raise ValueError(
            "None of the metadata SampleIDs match the FASTQ files.\n"
            f"  Metadata IDs (first 3): {', '.join(df['SampleID'].head(3))}\n"
            f"  FASTQ samples (first 3): {', '.join(samples[:3])}\n"
            "  SampleID should be the file name before the read suffix, e.g. "
            "'001_S1' for 001_S1_L001_R1_001.fastq.gz (the _S<n> part may be omitted)."
        )

    messages = []
    if unmatched:
        messages.append(
            f"{len(unmatched)} metadata row(s) matched no FASTQ file and were ignored: "
            + ", ".join(unmatched[:10]) + (" ..." if len(unmatched) > 10 else "")
        )
    if collisions:
        messages.append(
            "Metadata rows mapping to an already-matched sample were ignored: "
            + ", ".join(collisions[:10])
        )

    cols = list(df.columns)
    rows, missing = [], []
    for s in samples:
        if s in mapping:
            r = mapping[s].copy()
            r["SampleID"] = s
        else:
            r = pd.Series({c: "" for c in cols})
            r["SampleID"] = s
            r["Group"] = UNASSIGNED
            missing.append(s)
        rows.append(r)
    out = pd.DataFrame(rows, columns=cols)

    empty = out["Group"] == ""
    if empty.all():
        raise ValueError(
            "The 'Group' column is empty for every sample. Fill it in, or run "
            "without --metadata to skip group-based plots."
        )
    if empty.any():
        messages.append(
            f"{int(empty.sum())} sample(s) have an empty Group; labelled '{UNASSIGNED}': "
            + ", ".join(out.loc[empty, "SampleID"].head(10))
        )
        out.loc[empty, "Group"] = UNASSIGNED
    if missing:
        messages.append(
            f"{len(missing)} FASTQ sample(s) are not in the metadata; they are still "
            f"processed and labelled '{UNASSIGNED}': "
            + ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else "")
        )
    if out["Group"].nunique() < 2:
        messages.append(
            "Only one group present; group comparisons (PCA ellipses, differential "
            "abundance) need at least two."
        )
    return out, messages


def write_resolved_metadata(path, samples, out_path):
    """Resolve metadata against samples and write it to out_path (TSV).

    Returns the list of messages. Only rewrites the file if content changed so
    Snakemake does not see a spurious modification.
    """
    out, messages = resolve_metadata(path, samples)
    text = out.to_csv(sep="\t", index=False)
    if not (os.path.isfile(out_path) and open(out_path).read() == text):
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        with open(out_path, "w") as fh:
            fh.write(text)
    return messages
