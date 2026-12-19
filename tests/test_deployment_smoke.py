"""Deployment smoke tests for DNAflexure's packaged assets and descriptors."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from dnaflex_analysis import REGISTRY, DEFORMATION_MODES  # noqa: E402

EXAMPLES = [
    "single_sequence_example.fasta",
    "single_sequence_plain.txt",
    "multi_sequence_aligned.fasta",
    "wrapped_sequence_plain.txt",
    "two_group_combined.fasta",
    "long_sequence_example.fasta",
    "ambiguous_sequence_qc.fasta",
]


def test_all_home_example_files_exist():
    for name in EXAMPLES:
        assert (ROOT / "datasets" / name).is_file(), name


def test_home_schematic_exists_and_is_nonempty():
    image = ROOT / "flexibility_modes.webp"
    assert image.is_file() and image.stat().st_size > 10_000


def test_every_descriptor_has_one_of_three_modes():
    assert set(DEFORMATION_MODES) == {"Bending", "Twisting", "Stretching"}
    assert REGISTRY
    for name, descriptor in REGISTRY.items():
        assert descriptor.get("deformation_mode") in DEFORMATION_MODES, name


def test_example_reader_has_embedded_fallback():
    source = (ROOT / "app.py").read_text(encoding="utf-8")
    assert "def read_example(name):" in source
    assert "Self-contained fallback examples" in source
    assert "datasets" in source
