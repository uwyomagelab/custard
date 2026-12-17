import base64
import importlib.util
import os

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "scripts", "generate_report.py")
# 1x1 transparent PNG
PNG = base64.b64decode(
    "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mNkYPhfDwAChwGA60e6kgAAAABJRU5ErkJggg==")


def load():
    spec = importlib.util.spec_from_file_location("generate_report", SCRIPT)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def test_rarefaction_png_is_embedded(tmp_path):
    p = tmp_path / "r.png"
    p.write_bytes(PNG)
    html = load().build_rarefaction(str(p))
    assert "data:image/png;base64," in html and "Rarefaction curves" in html


def test_missing_rarefaction_gives_placeholder(tmp_path):
    html = load().build_rarefaction(str(tmp_path / "nope.png"))
    assert "not found" in html and "<img" not in html
