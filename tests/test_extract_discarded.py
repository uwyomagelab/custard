import gzip
import os
import subprocess
import sys

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "scripts", "extract_discarded_reads.py")


def fq(path, ids):
    with gzip.open(path, "wt") as f:
        for i in ids:
            f.write(f"@{i} 1:N\nACGT\n+\nIIII\n")


def run(tmp_path, samples):
    return subprocess.run(
        [sys.executable, SCRIPT, "--trimmed_dir", str(tmp_path / "t"),
         "--filtered_dir", str(tmp_path / "f"), "--output_fasta", str(tmp_path / "out.fa"),
         "--read1_suffix", "_L001_R1_001.fastq.gz", "--samples", *samples],
        capture_output=True, text=True)


def test_only_filtered_out_reads_are_reported(tmp_path):
    (tmp_path / "t").mkdir()
    (tmp_path / "f").mkdir()
    fq(tmp_path / "t" / "S1_S1_L001_R1_001.fastq.gz", ["r1", "r2", "r3", "r4"])
    fq(tmp_path / "f" / "S1_S1_F_filt.fastq.gz", ["r1", "r2", "r3"])  # r4 discarded
    r = run(tmp_path, ["S1_S1"])
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "out.fa").read_text().count(">") == 1
    assert "r4" in (tmp_path / "out.fa").read_text()


def test_wrong_filename_pattern_fails_loudly(tmp_path):
    (tmp_path / "t").mkdir()
    (tmp_path / "f").mkdir()
    fq(tmp_path / "t" / "S1_S1_L001_R1_001.fastq.gz", ["r1", "r2"])
    fq(tmp_path / "f" / "S1_S1_other_name.fastq.gz", ["r1", "r2"])
    r = run(tmp_path, ["S1_S1"])
    assert r.returncode != 0 and "Refusing" in r.stderr


def test_sample_with_no_filtered_file_is_all_discarded_with_warning(tmp_path):
    (tmp_path / "t").mkdir()
    (tmp_path / "f").mkdir()
    for s in ["A_S1", "B_S2"]:
        fq(tmp_path / "t" / f"{s}_L001_R1_001.fastq.gz", ["r1", "r2"])
    fq(tmp_path / "f" / "A_S1_F_filt.fastq.gz", ["r1", "r2"])  # B fully failed
    r = run(tmp_path, ["A_S1", "B_S2"])
    assert r.returncode == 0 and "WARNING: no filtered file for B_S2" in r.stdout
    assert (tmp_path / "out.fa").read_text().count(">") == 2
