"""Smoke tests for the Results visualization and publication export layer."""
from __future__ import annotations

import io
import unittest
import warnings
import zipfile

from dnaflex_analysis import REGISTRY, available_descriptors, profile_sequence, sequence_level_table
from dnaflex_visuals import results_publication_bundle, comparison_publication_bundle


SEQUENCE = (
    "ATGCGTACGATCGGCTAACGTAGCTAGGCTAACGTTAGCGATCGATGCTAGCTAGGCTA"
    "ACGTTAGCGATCGATGCTAGCTAGGCTA"
)


class ResultsVisualizationTests(unittest.TestCase):
    def test_all_available_descriptor_profiles_have_expected_length(self):
        for descriptor in available_descriptors(REGISTRY):
            positions, values = profile_sequence(SEQUENCE, descriptor)
            expected = len(SEQUENCE) - int(REGISTRY[descriptor]["k"]) + 1
            self.assertEqual(len(positions), expected, descriptor)
            self.assertEqual(len(values), expected, descriptor)

    def test_results_export_contains_figures_and_underlying_data(self):
        descriptor = available_descriptors(REGISTRY)[0]
        records = [("replicate_1", SEQUENCE), ("replicate_2", SEQUENCE[:-1] + "T")]
        table = sequence_level_table(records, [descriptor])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            payload = results_publication_bundle(records, descriptor, table, REGISTRY)
        with zipfile.ZipFile(io.BytesIO(payload)) as archive:
            names = archive.namelist()
            for extension in ("pdf", "svg", "tif", "png"):
                self.assertTrue(any(name.endswith("." + extension) for name in names))
            self.assertTrue(any("profile_values.csv" in name for name in names))
            self.assertTrue(any("sequence_statistics.csv" in name for name in names))
            self.assertIn("EXPORT_NOTES.txt", names)

    def test_short_sequences_are_reported_in_export_notes(self):
        descriptor = available_descriptors(REGISTRY)[0]
        records = [("too_short", "A"), ("valid", SEQUENCE)]
        table = sequence_level_table(records, [descriptor])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            payload = results_publication_bundle(records, descriptor, table, REGISTRY)
        with zipfile.ZipFile(io.BytesIO(payload)) as archive:
            notes = archive.read("EXPORT_NOTES.txt").decode("utf-8")
        self.assertIn("Records excluded as shorter than k: 1", notes)

    def test_two_group_export_accepts_selected_descriptor(self):
        descriptor = available_descriptors(REGISTRY)[0]
        group_a = [("A1", SEQUENCE), ("A2", SEQUENCE[:-1] + "T")]
        group_b = [("B1", SEQUENCE[1:] + "A"), ("B2", SEQUENCE[2:] + "AT")]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            payload = comparison_publication_bundle(group_a, group_b, descriptors=[descriptor])
        with zipfile.ZipFile(io.BytesIO(payload)) as archive:
            names = archive.namelist()
        self.assertIn("comparison_statistics.csv", names)
        self.assertIn("PLOT_NOTES.txt", names)


if __name__ == "__main__":
    unittest.main()
