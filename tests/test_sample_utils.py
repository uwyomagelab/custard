import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
from sample_utils import discover_samples, resolve_metadata, write_resolved_metadata  # noqa: E402

R1, R2 = "_L001_R1_001.fastq.gz", "_L001_R2_001.fastq.gz"


@pytest.fixture
def fq(tmp_path):
    names = ["DM00550V1PQ55_S175", "002A_S3", "002_S2", "PCRBlnk_S52"]
    for n in names:
        (tmp_path / f"{n}{R1}").touch()
        (tmp_path / f"{n}{R2}").touch()
    (tmp_path / f"orphan_S9{R1}").touch()  # no R2
    return tmp_path


def meta(tmp_path, text, name="m.tsv"):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_discover_skips_orphan(fq):
    s, w = discover_samples(str(fq), R1, R2)
    assert sorted(s) == sorted(["DM00550V1PQ55_S175", "002A_S3", "002_S2", "PCRBlnk_S52"])
    assert len(w) == 1 and "orphan" in w[0]


def test_exact_ids(fq, tmp_path):
    s, _ = discover_samples(str(fq), R1, R2)
    out, msgs = resolve_metadata(meta(tmp_path, "SampleID\tGroup\n002_S2\tA\n002A_S3\tB\n"), s)
    assert dict(zip(out.SampleID, out.Group))["002_S2"] == "A"


def test_full_filename_ids(fq, tmp_path):  # the Run5 failure
    s, _ = discover_samples(str(fq), R1, R2)
    out, _ = resolve_metadata(meta(tmp_path, f"SampleID\tGroup\n002_S2{R1}\tA\n002A_S3{R2}\tB\n"), s)
    g = dict(zip(out.SampleID, out.Group))
    assert g["002_S2"] == "A" and g["002A_S3"] == "B"


def test_ids_without_S_tag(fq, tmp_path):  # reported by external user
    s, _ = discover_samples(str(fq), R1, R2)
    out, _ = resolve_metadata(meta(tmp_path, "SampleID\tGroup\nDM00550V1PQ55\tA\n002\tB\n"), s)
    g = dict(zip(out.SampleID, out.Group))
    assert g["DM00550V1PQ55_S175"] == "A" and g["002_S2"] == "B"


def test_all_fastq_samples_kept_when_metadata_partial(fq, tmp_path):  # "only 3 of 93"
    s, _ = discover_samples(str(fq), R1, R2)
    out, msgs = resolve_metadata(meta(tmp_path, "SampleID\tGroup\n002_S2\tA\nghost\tB\n"), s)
    assert len(out) == len(s)
    assert dict(zip(out.SampleID, out.Group))["PCRBlnk_S52"] == "Unassigned"
    assert any("ghost" in m for m in msgs)


def test_blanks_not_required(fq, tmp_path):
    s, _ = discover_samples(str(fq), R1, R2)
    out, _ = resolve_metadata(meta(tmp_path, "SampleID\tGroup\n002_S2\tA\n002A_S3\tB\n"), s)
    assert len(out) == len(s)


def test_nothing_matches_is_error(fq, tmp_path):
    s, _ = discover_samples(str(fq), R1, R2)
    with pytest.raises(ValueError, match="None of the metadata"):
        resolve_metadata(meta(tmp_path, "SampleID\tGroup\nsample1\tA\nsample2\tB\n"), s)


def test_missing_group_column(fq, tmp_path):
    s, _ = discover_samples(str(fq), R1, R2)
    with pytest.raises(ValueError, match="Group"):
        resolve_metadata(meta(tmp_path, "SampleID\tTreatment\n002_S2\tA\n"), s)


def test_csv_bom_crlf_and_header_variants(fq, tmp_path):
    s, _ = discover_samples(str(fq), R1, R2)
    p = tmp_path / "x.csv"
    p.write_bytes("﻿sample_id,group,site\r\n002_S2,A,x\r\n002A_S3,B,y\r\n".encode("utf-8"))
    out, _ = resolve_metadata(str(p), s)
    assert list(out.columns[:2]) == ["SampleID", "Group"] and "site" in out.columns


def test_ambiguous_untagged_id_not_guessed(tmp_path):
    for n in ["X_S1", "X_S2"]:
        (tmp_path / f"{n}{R1}").touch()
        (tmp_path / f"{n}{R2}").touch()
    s, _ = discover_samples(str(tmp_path), R1, R2)
    with pytest.raises(ValueError):
        resolve_metadata(meta(tmp_path, "SampleID\tGroup\nX\tA\n"), s)


def test_write_resolved_is_idempotent(fq, tmp_path):
    s, _ = discover_samples(str(fq), R1, R2)
    m = meta(tmp_path, "SampleID\tGroup\n002_S2\tA\n002A_S3\tB\n")
    out = str(tmp_path / "res" / "r.tsv")
    write_resolved_metadata(m, s, out)
    t1 = os.stat(out).st_mtime_ns
    write_resolved_metadata(m, s, out)
    assert os.stat(out).st_mtime_ns == t1
