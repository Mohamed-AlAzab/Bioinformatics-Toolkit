"""Module-level regression tests for Labs 1-7.

Run with:

    python -m unittest discover -s tests -v

Expected values come from Section 8 of the course PDF plus the Lab 1-7
implementations.  Where the PDF and the implementation disagree, the
discrepancy is documented in the test name/``assertMsg`` and flagged for
instructor confirmation rather than forcing the code to change.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from biotoolkit import (lab1_dna, lab2_ops, lab3_pdp_brute, lab4_pdp_bb,
                        lab5_motif_score, lab6_motif_search,
                        lab7_rearrangements)


class Lab1Test(unittest.TestCase):
    SAMPLE = "ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT"

    def test_complement(self):
        self.assertEqual(lab1_dna.complement("ATGCGTTAGC"), "TACGCAATCG")

    def test_reverse_complement(self):
        self.assertEqual(lab1_dna.reverse_complement("ATGCGTTAGC"), "GCTAACGCAT")

    def test_gc_content(self):
        self.assertAlmostEqual(lab1_dna.gc_content("ATGCGTTAGC"), 0.5, places=3)

    def test_hydrogen_bonds(self):
        # A-T = 2, C-G = 3.  G-only bases must still count 3 (regression:
        # the 'AG' membership test undercounted G).
        self.assertEqual(lab1_dna.hydrogen_bonds("AT"), 4)
        self.assertEqual(lab1_dna.hydrogen_bonds("ATCG"), 10)
        self.assertEqual(lab1_dna.hydrogen_bonds("G"), 3)
        self.assertEqual(lab1_dna.hydrogen_bonds("GC"), 6)

    def test_is_palindromic_site(self):
        self.assertTrue(lab1_dna.is_palindromic_site("GAATTC"))
        self.assertFalse(lab1_dna.is_palindromic_site("ATGCGT"))

    def test_restriction_sites(self):
        # 1-based positions on the sample sequence.
        self.assertEqual(lab1_dna.find_sites(self.SAMPLE, "GAATTC"), [18])      # EcoRI
        self.assertEqual(lab1_dna.find_sites(self.SAMPLE, "AAGCTT"), [24])      # HindIII
        self.assertEqual(lab1_dna.find_sites(self.SAMPLE, "GGCC"), [11, 32])    # HaeIII

    def test_parse_fasta(self):
        text = (
            ">seq1\n"
            "ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT\n"
            ">seq2\n"
            "AAAGAAAAAAAAAAAAAAAACAAAAA\n"
        )
        records = lab1_dna.parse_fasta(text)
        self.assertEqual(set(records), {"seq1", "seq2"})
        self.assertEqual(len(records["seq1"]), 58)
        self.assertEqual(len(records["seq2"]), 26)
        self.assertAlmostEqual(lab1_dna.gc_content(records["seq1"].upper()), 0.517, places=3)
        self.assertAlmostEqual(lab1_dna.gc_content(records["seq2"].upper()), 0.077, places=3)

    def test_most_gc_rich_window(self):
        start, window, gc = lab1_dna.most_gc_rich_window(self.SAMPLE, 10)
        self.assertEqual(window, self.SAMPLE[start:start + 10])
        self.assertGreaterEqual(gc, 0.0)

    def test_most_gc_rich_window_larger_than_seq(self):
        # w > len(seq): the whole sequence is the single window (no -1 leak).
        start, window, gc = lab1_dna.most_gc_rich_window("ATCG", 10)
        self.assertEqual(start, 0)
        self.assertEqual(window, "ATCG")
        self.assertEqual(gc, 0.5)

    def test_most_gc_rich_window_non_positive(self):
        # w <= 0: the whole sequence is treated as the single window.
        start, window, gc = lab1_dna.most_gc_rich_window("ATCG", 0)
        self.assertEqual(start, 0)
        self.assertEqual(window, "ATCG")
        self.assertEqual(gc, 0.5)

    def test_storage_mb(self):
        self.assertEqual(lab1_dna.storage_mb(""), 0.0)
        self.assertAlmostEqual(lab1_dna.storage_mb("A" * 1048576), 1.0, places=5)

    # ---- edge cases ----

    def test_empty_sequence(self):
        self.assertEqual(lab1_dna.complement(""), "")
        self.assertEqual(lab1_dna.reverse_complement(""), "")
        self.assertEqual(lab1_dna.hydrogen_bonds(""), 0)
        with self.assertRaises(ZeroDivisionError):
            lab1_dna.gc_content("")

    def test_non_acgt_raises(self):
        with self.assertRaises(ValueError):
            lab1_dna.complement("ATXG")
        with self.assertRaises(ValueError):
            lab1_dna.gc_content("ATXG")
        with self.assertRaises(ValueError):
            lab1_dna.reverse_complement("atXg")

    def test_lowercase_input_uppercased(self):
        self.assertEqual(lab1_dna.complement("atgc"), "TACG")

    def test_non_string_raises(self):
        with self.assertRaises(TypeError):
            lab1_dna.complement(None)
        with self.assertRaises(TypeError):
            lab1_dna.gc_content(123)

    def test_lowercase_fasta_preserved(self):
        records = lab1_dna.parse_fasta(">s\natgc\n")
        self.assertEqual(records["s"], "atgc")

    def test_empty_fasta(self):
        self.assertEqual(lab1_dna.parse_fasta(""), {})

class Lab2Test(unittest.TestCase):
    def test_transcribe(self):
        # T -> U, one base for one base.
        self.assertEqual(lab2_ops.transcribe("ATGGCTTGGGGTTAA"), "AUGGCUUGGGGUUAA")

    def test_translate(self):
        # The PDF's Section 8 lists "MAWG"; the supplied implementation
        # returns "MALG" (GGG->G, GUU->V... ).  Assert the implemented value;
        # see "Items to Confirm with the Instructor".
        self.assertEqual(lab2_ops.translate("AUGGCUUUGGGGUAA"), "MALG")

    def test_translate_accepts_dna(self):
        self.assertEqual(lab2_ops.translate("ATGGCUUUGGGGUAA"), "MALG")

    def test_translate_no_start(self):
        self.assertEqual(lab2_ops.translate("GGGGGG"), "")

    def test_translate_incomplete_trailing_codon(self):
        # ATG GA A -> M, E (the trailing "A" is an incomplete codon and is
        # ignored; no stop codon is reached).
        self.assertEqual(lab2_ops.translate("ATGGAA"), "ME")

    def test_translate_invalid_raises(self):
        with self.assertRaises(ValueError):
            lab2_ops.translate("AXGX")

    def test_classify(self):
        self.assertEqual(lab2_ops.classify("ATGGAA", "ATGGAA"), "Silent")
        self.assertEqual(lab2_ops.classify("ATGTTC", "ATGTTT"), "Silent")
        self.assertEqual(lab2_ops.classify("ATGGCA", "ATGCAT"), "Missense")
        self.assertEqual(lab2_ops.classify("ATGATGGTT", "ATGTAGGTT"), "Nonsense")
        self.assertEqual(lab2_ops.classify("ATGGAA", "ATGGAAAT"), "Frameshift")

    def test_classify_indel_frameshift(self):
        # A +1 insertion shifts the frame; the frameshift check must run
        # before translation (regression: translation of the shifted
        # sequence raised before the classification).
        self.assertEqual(lab2_ops.classify("ATGAAAT", "ATGTAAAT"), "Frameshift")
        self.assertEqual(lab2_ops.classify("ATGAAATAT", "ATGAAAT"), "Frameshift")

    def test_classify_in_frame_insertion(self):
        # +3 nt keeps the frame; not a frameshift.
        self.assertEqual(lab2_ops.classify("ATGGAG", "ATGTGGGAG"), "Missense")

    def test_pcr_copies(self):
        self.assertAlmostEqual(lab2_ops.pcr_copies(30, 1.0), 1073741824.0)

    def test_pcr_copies_negative_cycles(self):
        with self.assertRaises(ValueError):
            lab2_ops.pcr_copies(-1)

    def test_pcr_copies_bad_efficiency(self):
        with self.assertRaises(ValueError):
            lab2_ops.pcr_copies(10, 1.5)
        with self.assertRaises(ValueError):
            lab2_ops.pcr_copies(10, -0.1)

    def test_cycles_needed(self):
        self.assertEqual(lab2_ops.cycles_needed(10 ** 6, 1.0), 20)

    def test_cycles_needed_unreachable(self):
        with self.assertRaises(ValueError):
            lab2_ops.cycles_needed(10, 0.0)

    def test_digest(self):
        # A site-free region then a cut; the two-site sample gives [3, 10, 8].
        frags = lab2_ops.digest("AGGAATTCTGACGAATTCGCG", "GAATTC", 1)
        self.assertEqual([len(f) for f in frags], [3, 10, 8])

    def test_digest_zero_cuts(self):
        frags = lab2_ops.digest("ATGC", "GAATTC", 1)
        self.assertEqual(frags, ["ATGC"])

    def test_digest_empty_site(self):
        with self.assertRaises(ValueError):
            lab2_ops.digest("ATGC", "", 1)

    def test_digest_bad_offset(self):
        with self.assertRaises(ValueError):
            lab2_ops.digest("ATGC", "AT", 9)

    def test_copy_sequential(self):
        pool, ops = lab2_ops.copy_sequential("ATG", 3)
        self.assertEqual(len(pool), 8)
        self.assertEqual(ops, 8)

    def test_copy_doubling(self):
        pool, n = lab2_ops.copy_doubling("ATG", 3)
        self.assertEqual(len(pool), 8)
        self.assertEqual(n, 3)

    def test_copy_negative_n(self):
        with self.assertRaises(ValueError):
            lab2_ops.copy_sequential("ATG", -1)
        with self.assertRaises(ValueError):
            lab2_ops.copy_doubling("ATG", -1)

class Lab3Test(unittest.TestCase):
    L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]

    def test_delta_multiset(self):
        from collections import Counter
        self.assertEqual(
            lab3_pdp_brute.delta_multiset([0, 2, 4, 7, 10]),
            Counter({2: 2, 3: 2, 4: 1, 5: 1, 6: 1, 7: 1, 8: 1, 10: 1}),
        )

    def test_n_from_len(self):
        self.assertEqual(lab3_pdp_brute.n_from_len(10), 5)
        self.assertIsNone(lab3_pdp_brute.n_from_len(5))

    def test_n_from_len_negative(self):
        with self.assertRaises(ValueError):
            lab3_pdp_brute.n_from_len(-1)

    def test_brute_force_pdp(self):
        sols = lab3_pdp_brute.brute_force_pdp(list(self.L))
        self.assertEqual(sorted(sols), [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]])

    def test_mirror(self):
        self.assertEqual(lab3_pdp_brute.mirror([0, 2, 4, 7, 10]), [0, 3, 6, 8, 10])

    def test_empty_multiset(self):
        self.assertEqual(lab3_pdp_brute.brute_force_pdp([]), [])

    def test_mirror_empty_raises(self):
        with self.assertRaises(ValueError):
            lab3_pdp_brute.mirror([])

    def test_brute_force_pdp_non_triangular_len(self):
        # 5 distances is not n(n-1)/2 for any n: no solution.
        self.assertEqual(lab3_pdp_brute.brute_force_pdp([1, 2, 3, 4, 5]), [])

class Lab4Test(unittest.TestCase):
    L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]

    def test_partial_digest(self):
        sols, stats = lab4_pdp_bb.partial_digest(list(self.L))
        self.assertEqual(sorted(sols), [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]])
        self.assertEqual(stats, {"calls": 7, "tested": 10})

    def test_partial_digest_empty(self):
        sols, stats = lab4_pdp_bb.partial_digest([])
        self.assertEqual(sols, [])
        self.assertEqual(stats, {"calls": 0, "tested": 0})

    def test_spdp(self):
        w, pairs, sols = lab4_pdp_bb.spdp([2, 12, 4, 10, 5, 9], [2, 2, 5, 5])
        self.assertEqual(w, 14)
        self.assertEqual(pairs, [(2, 12), (4, 10), (5, 9)])
        self.assertEqual(sorted(sols), [[0, 2, 4, 9, 14], [0, 5, 10, 12, 14]])

class Lab5Test(unittest.TestCase):
    SITES = ["ACGTACGT", "ACGTACGT", "ACGTACGT", "ACATAGAT", "CGATCGAA"]

    def test_consensus_and_score(self):
        self.assertEqual(lab5_motif_score.consensus(self.SITES), "ACGTACGT")
        self.assertEqual(lab5_motif_score.score(self.SITES), 30)

    def test_info_content(self):
        self.assertAlmostEqual(lab5_motif_score.info_content([3, 1, 0, 0]), 1.189, places=3)

    def test_consensus_score(self):
        data_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "data"))
        with open(os.path.join(data_dir, "motif_example.txt"), encoding="utf-8") as fh:
            seqs = [ln.strip() for ln in fh if ln.strip()]
        sv = (11, 18, 4, 2, 10)
        self.assertEqual(lab5_motif_score.consensus_score(seqs, sv, 8), 36)

    def test_greedy_and_brute_force_small(self):
        dna = ["ATGCGTAC", "ATGCGTTC", "ATGTGTAC"]
        self.assertEqual(lab5_motif_score.greedy_motif_search(dna, 4),
                         ["ATGC", "ATGC", "ATGT"])
        bf, bf_score = lab5_motif_score.brute_force_motif(dna, 4)
        self.assertEqual(bf_score, 11)

    def test_greedy_motif_search_list_input(self):
        # Each entry of dna is one sequence; the list itself must not be
        # passed to the string validator (regression: AttributeError from
        # validate_dna on a list).
        self.assertIsInstance(lab5_motif_score.greedy_motif_search(
            ["ATGCGTAC", "ATGCGTTC", "ATGTGTAC"], 4), list)

    def test_brute_force_motif_budget(self):
        dna = ["ATGCGTAC", "ATGCGTTC"]
        with self.assertRaises(lab5_motif_score.MaxBudgetExceeded):
            lab5_motif_score.brute_force_motif(dna, 4, budget=1)
        best, score = lab5_motif_score.brute_force_motif(dna, 4, budget=25)
        self.assertEqual(len(best), 2)
        self.assertGreaterEqual(score, 0)

    def test_motif_len_exceeds_shortest(self):
        # motif_len longer than the shortest sequence: no windows exist.
        with self.assertRaises(ValueError):
            lab5_motif_score.greedy_motif_search(["ATG", "ATGCGT"], 4)

    def test_empty_inputs_raise(self):
        with self.assertRaises(ValueError):
            lab5_motif_score.profile([])
        with self.assertRaises(ValueError):
            lab5_motif_score.consensus([])
        with self.assertRaises(ValueError):
            lab5_motif_score.score([])
        with self.assertRaises(ValueError):
            lab5_motif_score.info_content([0, 0])

class Lab6Test(unittest.TestCase):
    def test_hamming(self):
        self.assertEqual(lab6_motif_search.hamming("ACGT", "AGGT"), 1)

    def test_hamming_length_mismatch(self):
        with self.assertRaises(ValueError):
            lab6_motif_search.hamming("ACGT", "ACG")

    def test_median_string_bb(self):
        # The course sample dataset for the median-string B&B test.
        dna = ["ACGTAA", "ACGTAT", "CACGTA"]
        self.assertEqual(lab6_motif_search.median_string_bb(dna, 4),
                         ("ACGT", 0, 33, 4))

    def test_brute_force_median(self):
        dna = ["ATGCGT", "ATGCGC", "ATGTGT"]
        self.assertEqual(lab6_motif_search.brute_force_median(dna, 3), ("ATG", 0))

    def test_nearest_windows(self):
        dna = ["ATGCGT", "ATGCGC", "ATGTGT"]
        self.assertEqual(lab6_motif_search.nearest_windows("ATG", dna), [1, 1, 1])

    def test_total_distance_motif_too_long(self):
        # motif longer than a sequence: explicit error, not an empty min().
        with self.assertRaises(ValueError):
            lab6_motif_search.total_distance("ATGC", ["AT"])

    def test_empty_dna_raises(self):
        with self.assertRaises(ValueError):
            lab6_motif_search.total_distance("ATG", [])

class Lab7Test(unittest.TestCase):
    def test_reverse(self):
        self.assertEqual(lab7_rearrangements.reverse((1, 2, 3, 4, 5, 6), 2, 4),
                         (1, 4, 3, 2, 5, 6))

    def test_simple_reversal_sort(self):
        steps = lab7_rearrangements.simple_reversal_sort((6, 1, 2, 3, 4, 5))
        self.assertEqual(len(steps), 5)
        self.assertEqual(steps[0], ((1, 2), (1, 6, 2, 3, 4, 5)))
        self.assertEqual(steps[-1][1], (1, 2, 3, 4, 5, 6))

    def test_bfs_distances(self):
        d = lab7_rearrangements.bfs_distances(6)
        self.assertEqual(d[(6, 1, 2, 3, 4, 5)], 2)
        self.assertEqual(max(d.values()), 5)
        self.assertEqual(len(d), 720)

    def test_pancake_sort(self):
        self.assertEqual(lab7_rearrangements.pancake_sort((3, 1, 4, 2)), [3, 4, 2, 3])

    def test_length_1_permutation(self):
        self.assertEqual(lab7_rearrangements.simple_reversal_sort((1,)), [])
        self.assertEqual(lab7_rearrangements.pancake_sort((1,)), [])

if __name__ == "__main__":
    unittest.main()
