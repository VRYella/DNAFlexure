"""Tests for multi-sequence comparative visualizations."""
from __future__ import annotations
import io
import unittest
import zipfile
import warnings
import numpy as np
import matplotlib.pyplot as plt
from dnaflex_analysis import REGISTRY, available_descriptors
from dnaflex_visuals import (comparative_profile_matrix, comparative_heatmap_figure,
    comparative_cluster_figure, comparative_pca_figure, comparative_overview_figure,
    comparative_publication_bundle)

SEED = "ATGCGTACGATCGGCTAACGTAGCTAGGCTAACGTTAGCGATCGATGCTAGCTAGGCTA"
RECORDS = [(f"sequence_{i+1}", SEED[i:] + SEED[:i]) for i in range(6)]

class ComparativeVisualizationTests(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    @classmethod
    def setUpClass(cls):
        cls.descriptors = available_descriptors(REGISTRY)[:6]
        cls.native, cls.zscores, cls.long_table = comparative_profile_matrix(RECORDS, cls.descriptors, REGISTRY)

    def test_native_values_are_not_overwritten_by_standardization(self):
        self.assertEqual(list(self.native.columns), self.descriptors)
        self.assertTrue(np.isfinite(self.native.to_numpy(dtype=float)).any())
        for col in self.zscores.columns:
            values = self.zscores[col].dropna().to_numpy(dtype=float)
            if len(values) > 1:
                self.assertAlmostEqual(float(np.mean(values)), 0.0, places=7)

    def test_duplicate_headers_are_disambiguated_and_short_records_excluded(self):
        records = [("duplicate", SEED), ("duplicate", SEED[:-1] + "T"), ("too_short", "A")]
        native, zscores, table = comparative_profile_matrix(records, self.descriptors, REGISTRY)
        self.assertIn("duplicate__record_2", native.index)
        self.assertNotIn("too_short", native.index)
        self.assertEqual(native.index.is_unique, True)

    def test_heatmap_and_three_mode_overview_render(self):
        fig = comparative_heatmap_figure(self.native, self.zscores, self.descriptors, REGISTRY)
        self.assertGreater(len(fig.axes), 0)
        plt.close(fig)
        overview = comparative_overview_figure(self.native, self.zscores, REGISTRY)
        self.assertGreater(len(overview.axes), 0)
        plt.close(overview)

    def test_cluster_and_pca_handle_complete_cases(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                fig, matrix, tree = comparative_cluster_figure(self.zscores, REGISTRY)
                self.assertGreaterEqual(len(matrix), 3)
                plt.close(fig)
            except ValueError as exc:
                self.assertIn("requires", str(exc))
            try:
                fig, matrix, scores, ratios, loadings = comparative_pca_figure(self.zscores, REGISTRY)
                self.assertEqual(scores.shape[0], len(matrix))
                self.assertEqual(loadings.shape[1], 2)
                plt.close(fig)
            except ValueError as exc:
                self.assertIn("requires", str(exc))

    def test_comparative_bundle_contains_data_and_notes(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            payload = comparative_publication_bundle(RECORDS, self.descriptors, REGISTRY)
        with zipfile.ZipFile(io.BytesIO(payload)) as archive:
            names = archive.namelist()
            self.assertIn("sequence_descriptor_native_means.csv", names)
            self.assertIn("sequence_descriptor_zscores.csv", names)
            self.assertIn("sequence_level_statistics_long.csv", names)
            self.assertIn("three_mode_overview.pdf", names)
            self.assertIn("COMPARATIVE_ANALYSIS_NOTES.txt", names)

if __name__ == "__main__":
    unittest.main()
