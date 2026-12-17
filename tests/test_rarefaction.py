import importlib.util
import os

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "scripts", "rarefaction.py")


def load():
    spec = importlib.util.spec_from_file_location("rarefaction", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_expected_richness_matches_known_values():
    import numpy as np
    m = load()
    counts = np.array([5, 3, 2])  # 10 reads, 3 ASVs
    r = m.expected_richness(counts, np.array([1, 10]))
    assert abs(r[0] - 1.0) < 1e-9 and abs(r[1] - 3.0) < 1e-9


def test_sample_with_fewer_than_100_reads_does_not_crash(tmp_path):
    # depths used to be empty for tiny samples
    (tmp_path / "a.tsv").write_text(
        "ASV\tbig\tblank\tempty\nA1\t500\t6\t0\nA2\t300\t3\t0\nA3\t10\t0\t0\n")
    (tmp_path / "m.tsv").write_text("SampleID\tGroup\nbig\tTreatment\nblank\tBlank\nempty\tBlank\n")
    out = tmp_path / "o" / "r.png"
    load().main(str(tmp_path / "a.tsv"), str(tmp_path / "m.tsv"), str(out))
    assert out.exists() and out.stat().st_size > 1000


def test_works_without_metadata(tmp_path):
    (tmp_path / "a.tsv").write_text("ASV\ts1\ts2\nA1\t5\t2\nA2\t1\t1\n")
    out = tmp_path / "r.png"
    load().main(str(tmp_path / "a.tsv"), None, str(out))
    assert out.exists()
