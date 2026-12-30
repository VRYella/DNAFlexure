import unittest
import numpy as np
from weblogo_analysis import parse_sequence_text, frequency_matrix, information_matrix

class WebLogoAnalysisTests(unittest.TestCase):
    def test_fasta_parser(self):
        rec = parse_sequence_text(">a\nACGT\n>b\nAAGT\n")
        self.assertEqual(rec, [("a","ACGT"),("b","AAGT")])

    def test_plain_one_sequence_per_line(self):
        rec = parse_sequence_text("ACGT\nAAGT\n")
        self.assertEqual([s for _,s in rec], ["ACGT","AAGT"])

    def test_frequency_matrix_and_ambiguous_base_handling(self):
        mat, cov = frequency_matrix(["ACNT","AGGT"])
        self.assertEqual(cov.tolist(), [2,2,1,2])
        self.assertAlmostEqual(mat.loc[1,"C"], .5)
        self.assertAlmostEqual(mat.loc[1,"G"], .5)

    def test_information_content_is_bounded(self):
        mat, cov = information_matrix(["AAAA","AAAA","AAAA"], small_sample_correction=False)
        self.assertTrue(np.all(mat.to_numpy() >= 0))
        self.assertTrue(np.all(mat.to_numpy() <= 2))
        self.assertAlmostEqual(mat.loc[0,"A"], 2.0)

    def test_unequal_lengths_rejected(self):
        with self.assertRaises(ValueError):
            frequency_matrix(["ACGT","ACG"])

if __name__ == "__main__":
    unittest.main()
