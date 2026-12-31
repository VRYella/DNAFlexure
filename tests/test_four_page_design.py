from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
APP = (ROOT / "app.py").read_text(encoding="utf-8")

def test_exactly_four_top_level_pages():
    match = re.search(r"tabs\s*=\s*st\.tabs\(\[(.*?)\]\)", APP, re.S)
    assert match is not None
    labels = re.findall(r"[\"\']([^\"\']+)[\"\']", match.group(1))
    assert labels == ["🏠 Home", "📥 Upload & Analyse", "📊 Results", "📚 Documentation"]

def test_advanced_analysis_is_inside_upload_page():
    assert 'with tabs[1]:' in APP
    assert 'page_head("Advanced analysis", "upload")' in APP
    assert 'with tabs[5]:' not in APP

def test_comparative_and_logo_modules_are_inside_results_page():
    assert 'with tabs[2]:' in APP
    assert 'page_head("Multi-sequence comparative analysis", "comparative")' in APP
    assert 'page_head("Sequence logo analysis", "results")' in APP
    assert 'with tabs[3]:' in APP

def test_input_modes_are_explicit():
    for mode in ("Single sequence", "Multiple sequences", "Two datasets (A and B)"):
        assert mode in APP

def test_version_is_670():
    assert (ROOT / "VERSION").read_text(encoding="utf-8").strip() == "6.7.0"
