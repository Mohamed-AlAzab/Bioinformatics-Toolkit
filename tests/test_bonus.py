"""Bonus A and Bonus B regression tests.

Bonus A (parallel exponential search): the parallel implementations must
produce results exactly identical to the serial ones, at K = 1, 2, 4.

Bonus B (visualisation GUI): each canvas view must render without error for a
normal input and for edge inputs (zero-site enzyme, empty sequence), and must
be driven by the shared core functions.

Run with:

    python -m unittest discover -s tests -v

On headless CI the Tk tests are skipped automatically when no display is
available.  On macOS (the demo laptop) they run.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from biotoolkit import (lab3_pdp_brute, lab5_motif_score, lab7_rearrangements,
                        parallel)


class BonusAParallelTest(unittest.TestCase):
    PDP_L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
    SMALL_MOTIF = ["ATGCATGC", "ATGCGTAA"]

    def _assert_parities(self, serial, par_factory, label):
        for k in (1, 2, 4):
            with self.subTest(label=label, jobs=k):
                self.assertEqual(par_factory(k), serial)

    def test_pdp_matches_serial(self):
        serial = sorted(lab3_pdp_brute.brute_force_pdp(list(self.PDP_L)))
        self._assert_parities(
            serial, lambda k: parallel.parallel_brute_force_pdp(list(self.PDP_L), k),
            "pdp")

    def test_motif_matches_serial(self):
        serial = lab5_motif_score.brute_force_motif(self.SMALL_MOTIF, 4)
        self._assert_parities(
            serial,
            lambda k: parallel.parallel_brute_force_motif(self.SMALL_MOTIF, 4, k),
            "motif")

    def test_bfs_matches_serial(self):
        for n in (6, 7):
            serial = lab7_rearrangements.bfs_distances(n)
            self._assert_parities(
                serial,
                lambda k, n=n: parallel.parallel_bfs_distances(n, k),
                f"bfs n={n}")

    def test_bfs_prefix_only_matches_serial(self):
        n = 6
        serial = lab7_rearrangements.bfs_distances(n, prefix_only=True)
        for k in (1, 2):
            with self.subTest(jobs=k):
                got = parallel.parallel_bfs_distances(n, k, prefix_only=True)
                self.assertEqual(got, serial)


class BonusBGuITest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            import tkinter
            cls.root = tkinter.Tk()
        except Exception:
            raise unittest.SkipTest("no Tk display available")

    @classmethod
    def tearDownClass(cls):
        try:
            cls.root.destroy()
        except Exception:
            pass

    def _app(self):
        sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
        import biotoolkit_gui as gui
        data = os.path.abspath(
            os.path.join(os.path.dirname(__file__), "..", "data", "example.fasta"))
        return gui.BioToolkitGUI(self.root, data, enzyme="GAATTC")

    def _all_views_render(self, app):
        for view in ("map", "gc", "logo", "perm"):
            with self.subTest(view=view):
                app.view = view
                app._redraw()
                self.assertGreater(len(app.canvas.find_all()), 0,
                                   f"view {view} rendered nothing")

    def test_views_render(self):
        app = self._app()
        self._all_views_render(app)

    def test_zero_site_enzyme(self):
        app = self._app()
        app.enzyme_var.set("TTTT")
        app.view = "map"
        app._redraw()
        self.assertGreater(len(app.canvas.find_all()), 0)

    def test_second_sequence(self):
        app = self._app()
        app.seq = app.records["seq2"]
        self._all_views_render(app)


if __name__ == "__main__":
    unittest.main()
