import gzip
import sqlite3
import sys
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))

from qtlift.liftover import lift_interval
from qtlift import paf_index


class PafIndexTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.paf = Path(tmp.name) / "pair.paf.gz"
        self.index = self.paf.with_name(self.paf.name + ".sqlite3")
        with gzip.open(self.paf, "wt") as handle:
            handle.write("ignored short row\n")
            # Same coverage and different start order: preserve the scanner's tie break.
            handle.write("chr\t100\t10\t30\t+\tB\t100\t40\t60\t20\t20\t9\tcg:Z:20M\n")
            handle.write("chr\t100\t0\t20\t-\tA\t100\t50\t70\t20\t20\t60\n")
            handle.write("chr\t100\t30\t40\t+\tB\t100\t60\t70\t10\t10\t60\n")
            handle.write("QTLIFT|ref|x|3000000000\t100\t1\t20\t-\tQTLIFT|ref|y|4000000000"
                         "\t100\t1\t20\t19\t19\t60\n")

    def test_repeated_queries_do_not_reopen_gzip_and_match_scanner(self):
        cases = [
            ("chr", 1, 40, None), ("chr", 11, 20, None), ("chr", 11, 20, "A"),
            ("chr", 21, 30, "A"), ("chr", 30, 30, "B"), ("chr", 31, 31, "B"),
            ("chr", 41, 60, None), ("absent", 1, 100, None),
            ("ref|x", 3000000002, 3000000020, "ref|y"),
        ]
        with patch("qtlift.liftover.overlapping_rows", paf_index._scan):
            expected = [lift_interval(self.paf, *case) for case in cases]
        self.assertEqual(lift_interval(self.paf, *cases[0]), expected[0])
        with patch.object(gzip, "open", side_effect=AssertionError("rescanned gzip")):
            actual = [lift_interval(self.paf, *case) for case in cases]
        self.assertEqual(actual, expected)
        self.assertEqual(actual[1][0].contig, "B")
        self.assertIsNone(actual[3][0])
        self.assertEqual((actual[-1][0].start, actual[-1][0].end), (4000000002, 4000000020))

    def test_unknown_files_are_preserved_and_scanned(self):
        for content in (b"broken", b""):
            with self.subTest(content=content):
                self.index.write_bytes(content)
                self.assertEqual(lift_interval(self.paf, "chr", 11, 20)[0].contig, "B")
                self.assertEqual(self.index.read_bytes(), content)

    def test_unrelated_database_is_preserved_even_with_matching_metadata(self):
        with closing(sqlite3.connect(self.index)) as db, db:
            db.execute("CREATE TABLE metadata (identity TEXT)")
            db.execute("INSERT INTO metadata VALUES (?)", (paf_index._identity(self.paf),))
            db.execute("CREATE TABLE notes (body TEXT)")
            db.execute("INSERT INTO notes VALUES ('keep me')")
        original = self.index.read_bytes()
        self.assertEqual(lift_interval(self.paf, "chr", 11, 20)[0].contig, "B")
        self.assertEqual(self.index.read_bytes(), original)

    def test_stale_sidecar_is_rebuilt(self):
        lift_interval(self.paf, "chr", 11, 20)
        with gzip.open(self.paf, "wt") as handle:
            handle.write("chr\t100\t0\t90\t+\tC\t100\t0\t90\t90\t90\t60\n")
        self.assertEqual(lift_interval(self.paf, "chr", 11, 20)[0].contig, "C")
        with patch.object(gzip, "open", side_effect=AssertionError("rescanned gzip")):
            self.assertEqual(lift_interval(self.paf, "chr", 11, 20)[0].contig, "C")

    def test_file_appearing_during_build_is_preserved(self):
        rows = paf_index._rows

        def concurrent_write(paf):
            if not self.index.exists():
                self.index.write_bytes(b"keep me")
            yield from rows(paf)

        with patch.object(paf_index, "_rows", concurrent_write):
            self.assertEqual(lift_interval(self.paf, "chr", 11, 20)[0].contig, "B")
        self.assertEqual(self.index.read_bytes(), b"keep me")

    def test_failed_publish_leaves_no_partial_sidecar_and_falls_back(self):
        with patch.object(Path, "hardlink_to", side_effect=PermissionError("read-only")):
            interval, warnings = lift_interval(self.paf, "chr", 11, 20)
        self.assertEqual(interval.contig, "B")
        self.assertIn("ambiguous", " ".join(warnings))
        self.assertEqual(list(self.paf.parent.iterdir()), [self.paf])


class LiftoverTests(unittest.TestCase):
    def test_liftover_from_cached_paf(self):
        with tempfile.TemporaryDirectory() as directory:
            paf = Path(directory) / "pair.paf.gz"
            with gzip.open(paf, "wt") as handle:
                handle.write(
                    "Chr1\t1000\t99\t900\t+\tTarget1\t2000\t499\t1300\t780\t801\t60"
                    "\ttp:A:P\tcg:Z:801M\n"
                )
            interval, warnings = lift_interval(paf, "Chr1", 200, 800, "Target1")
            self.assertEqual(
                (interval.contig, interval.start, interval.end, interval.strand),
                ("Target1", 600, 1200, "+"),
            )
            self.assertFalse(warnings)

    def test_liftover_merges_across_chunk_boundary(self):
        with tempfile.TemporaryDirectory() as directory:
            paf = Path(directory) / "pair.paf.gz"
            with gzip.open(paf, "wt") as handle:
                handle.write(
                    "QTLIFT|Chr1|0\t20000000\t0\t20000000\t+\tTarget1\t40000000"
                    "\t0\t20000000\t20000000\t20000000\t60\n"
                )
                handle.write(
                    "QTLIFT|Chr1|20000000\t20000000\t0\t20000000\t+\tTarget1\t40000000"
                    "\t20000000\t40000000\t20000000\t20000000\t60\n"
                )
            interval, _warnings = lift_interval(
                paf, "Chr1", 19_500_000, 20_500_000, "Target1"
            )
            self.assertEqual(
                (interval.contig, interval.start, interval.end, interval.strand),
                ("Target1", 19_500_000, 20_500_000, "+"),
            )
            self.assertEqual(interval.end - interval.start + 1, 1_000_001)

    def test_liftover_opposite_strand_chunks_stay_ambiguous(self):
        with tempfile.TemporaryDirectory() as directory:
            paf = Path(directory) / "pair.paf.gz"
            with gzip.open(paf, "wt") as handle:
                handle.write(
                    "QTLIFT|Chr1|0\t20000000\t0\t20000000\t+\tTarget1\t40000000"
                    "\t0\t20000000\t20000000\t20000000\t60\n"
                )
                handle.write(
                    "QTLIFT|Chr1|20000000\t20000000\t0\t20000000\t-\tTarget1\t40000000"
                    "\t20000000\t40000000\t20000000\t20000000\t60\n"
                )
            interval, warnings = lift_interval(
                paf, "Chr1", 19_500_000, 20_500_000, "Target1"
            )
            self.assertIn("ambiguous", " ".join(warnings).lower())
            self.assertLess(interval.end - interval.start + 1, 1_000_001)

    def test_liftover_distant_same_strand_blocks_not_merged(self):
        with tempfile.TemporaryDirectory() as directory:
            paf = Path(directory) / "pair.paf.gz"
            with gzip.open(paf, "wt") as handle:
                handle.write(
                    "QTLIFT|Chr1|0\t20000000\t0\t20000000\t+\tTarget1\t200000000"
                    "\t0\t20000000\t20000000\t20000000\t60\n"
                )
                handle.write(
                    "QTLIFT|Chr1|20000000\t20000000\t0\t20000000\t+\tTarget1\t200000000"
                    "\t100000000\t120000000\t20000000\t20000000\t60\n"
                )
            interval, warnings = lift_interval(
                paf, "Chr1", 19_500_000, 20_500_000, "Target1"
            )
            self.assertLess(interval.end - interval.start + 1, 1_000_001)
            self.assertIn("partial", " ".join(warnings).lower())


if __name__ == "__main__":
    unittest.main()
