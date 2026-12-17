import os
import subprocess
import sys

import pandas as pd

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "scripts", "annotate_asv_table.py")


def _inputs(tmp_path):
    (tmp_path / "a.tsv").write_text("ASV\tS1\tS2\nASV1\t5\t1\nASV2\t0\t9\n")
    (tmp_path / "t.tsv").write_text("ASV\tKingdom\tGenus\nASV1\tBacteria\tX\nASV2\tBacteria\tY\n")
    (tmp_path / "v.tsv").write_text("ASV\tvsearch_species\nASV1\tX y\nASV2\tY z\n")


def run(tmp_path, *extra):
    out = tmp_path / "out.tsv"
    r = subprocess.run([sys.executable, SCRIPT, "--asv_table", str(tmp_path / "a.tsv"),
                        "--primary_taxonomy", str(tmp_path / "t.tsv"), "--output", str(out),
                        "--method", "dada2", *extra], capture_output=True, text=True)
    return r, out


def test_without_vsearch(tmp_path):
    _inputs(tmp_path)
    r, out = run(tmp_path)
    assert r.returncode == 0, r.stderr
    cols = list(pd.read_csv(out, sep="\t").columns)
    assert not any(c.startswith("vsearch_") for c in cols) and "total" in cols


def test_with_vsearch(tmp_path):
    _inputs(tmp_path)
    r, out = run(tmp_path, "--vsearch_taxonomy", str(tmp_path / "v.tsv"))
    assert r.returncode == 0, r.stderr
    assert "vsearch_species" in pd.read_csv(out, sep="\t").columns


def test_dada2_style_columns_kingdom_species_and_unclassified(tmp_path):
    (tmp_path / "a.tsv").write_text("ASV\tS1\nASV1\t5\nASV2\t9\n")
    (tmp_path / "t.tsv").write_text(
        "ASV_ID\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tSpecies_naiveBayes\tSpecies_exact\tsequence\n"
        "ASV1\tBacteria\tP\tC\tO\tF\tG\tG nb\tG exact\tACGT\n"
        "ASV2\tBacteria\tP\tC\tO\tF\tG2\tUnclassified\tUnclassified\tACGT\n")
    out = tmp_path / "o.tsv"
    r = subprocess.run([sys.executable, SCRIPT, "--asv_table", str(tmp_path / "a.tsv"),
                        "--primary_taxonomy", str(tmp_path / "t.tsv"), "--output", str(out),
                        "--method", "dada2"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    df = pd.read_csv(out, sep="\t")
    assert list(df.columns).count("species") == 1          # no duplicate species column
    assert "domain" in df.columns                          # Kingdom kept
    assert df.set_index("ASV").loc["ASV1", "species"] == "G exact"
    assert "Primary species: 1 / 2" in r.stdout            # 'Unclassified' is not a call


def test_is_called():
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
    from annotate_asv_table import is_called
    s = pd.Series(["Escherichia coli", "Unclassified", None, "NA", " ", "unclassified"])
    assert is_called(s).tolist() == [True, False, False, False, False, False]
