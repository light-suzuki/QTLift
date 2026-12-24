import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))

from qtlift.analysis import (
    anchor_contig_distribution,
    combine_intervals,
    evaluate_synteny,
    marker_interval,
    orientation_audit,
    score_confidence,
    select_anchors,
)
from qtlift.models import Gene, Hit, Interval, Params


class SyntenyMajorContigTests(unittest.TestCase):
    """Unique anchors outside the adopted major contig must be visible and must not
    overstate confidence (#51)."""

    def _forward(self, contig, count, start=0):
        return [Hit(f"{contig}{i}", contig, start + i * 100, start + i * 100 + 10, "+", 100, 100, 1, "x", i * 90) for i in range(1, count + 1)]

    def test_tied_contigs_are_order_independent_for_anchors_and_markers(self):
        for counts in [(1, 1), (2, 2), (2, 2, 2), (3, 3, 1)]:
            with self.subTest(counts=counts):
                hits = [hit for contig, n in zip("ABC", counts) for hit in self._forward(contig, n)]
                leaders = [c for c, n in zip("ABC", counts) if n == max(counts)]
                anchors = anchor_contig_distribution(hits)
                marker, warnings, split = marker_interval(hits)
                self.assertIsNone(marker)
                for detail in (anchors, split):
                    self.assertIsNone(detail["major_contig"])
                    self.assertIsNone(detail["major_count"])
                    self.assertIsNone(detail["major_fraction"])
                    self.assertEqual(detail["tied_contigs"], leaders)
                    self.assertEqual(sum(row["count"] for row in detail["contigs"]), sum(counts))
                    self.assertFalse(any(row["contig"] in leaders for row in detail["minority"]))
                self.assertEqual(anchors, anchor_contig_distribution(hits[::-1]))
                self.assertEqual(marker_interval(hits[::-1]), (None, warnings, split))
                self.assertEqual(evaluate_synteny(hits)[:2], ("split", None))
                self.assertEqual(evaluate_synteny(hits), evaluate_synteny(hits[::-1]))

    def test_minority_anchors_warn_and_are_tracked(self):
        hits = self._forward("A", 3) + self._forward("B", 2, start=300)
        state, interval, warnings = evaluate_synteny(hits)
        self.assertEqual(state, "forward")
        self.assertEqual(interval.contig, "A")
        self.assertTrue(any("outside the major contig" in w for w in warnings))
        self.assertIn("B", " ".join(warnings))
        distribution = anchor_contig_distribution(hits)
        self.assertEqual(distribution["major_contig"], "A")
        self.assertEqual(distribution["major_count"], 3)
        self.assertEqual(distribution["total"], 5)
        self.assertEqual(distribution["major_fraction"], 0.6)
        self.assertEqual(len(distribution["minority"]), 2)
        self.assertTrue(all(x["contig"] == "B" for x in distribution["minority"]))

    def test_minority_fraction_caps_high(self):
        hits = self._forward("A", 3) + self._forward("B", 2, start=300)
        _state, synteny, _warnings = evaluate_synteny(hits)
        marker = Interval("A", 100, 500)
        confidence, _reasons, _warnings = score_confidence("forward", synteny, marker, None, hits, major_fraction=0.6)
        self.assertNotEqual(confidence, "High")
        confidence = score_confidence("forward", synteny, marker, None, hits, major_fraction=0.8)[0]
        self.assertEqual(confidence, "High")

    def test_all_anchors_same_contig_unchanged(self):
        hits = self._forward("A", 5)
        state, _interval, warnings = evaluate_synteny(hits)
        self.assertEqual(state, "forward")
        self.assertEqual(warnings, [])
        distribution = anchor_contig_distribution(hits)
        self.assertEqual(distribution["major_fraction"], 1.0)
        self.assertEqual(distribution["minority"], [])

    def test_four_of_five_warns_but_stays_high(self):
        hits = self._forward("A", 4) + self._forward("B", 1, start=400)
        _state, synteny, warnings = evaluate_synteny(hits)
        self.assertTrue(any("outside the major contig" in w for w in warnings))
        confidence = score_confidence("forward", synteny, Interval("A", 100, 500), None, hits, major_fraction=0.8)[0]
        self.assertEqual(confidence, "High")


class DistantAnchorTests(unittest.TestCase):
    """A stray unique hit far away on the same contig must not stretch the synteny interval."""

    MB = 1_000_000

    def _hits(self, positions, step=100_000, strand="+"):
        return [Hit(f"g{i}", "chr1", p, p + 1_000, strand, 100, 100, 1, "x", 5 * self.MB + i * step) for i, p in enumerate(positions)]

    def _main(self, count, start=10_000_000, step=100_000):
        return [start + i * step for i in range(count)]

    def test_single_distant_hit_is_left_out_and_reported(self):
        main = self._main(8)
        for index in (0, 4, 8):
            with self.subTest(index=index):
                hits = self._hits(main[:index] + [400 * self.MB] + main[index:])
                state, interval, warnings = evaluate_synteny(hits)
                self.assertEqual(state, "forward")
                self.assertEqual((interval.start, interval.end), (main[0], main[-1] + 1_000))
                self.assertEqual(len(warnings), 1)
                self.assertIn(f"g{index}->chr1:400,000,000-400,001,000", warnings[0])
                self.assertEqual(evaluate_synteny(hits[::-1]), (state, interval, warnings))
                distribution = anchor_contig_distribution(hits)
                self.assertEqual([x["anchor"] for x in distribution["distant"]], [f"g{index}"])
                self.assertEqual(distribution["locus_fraction"], 0.889)

    def test_reverse_interval_also_drops_the_distant_hit(self):
        hits = self._hits(self._main(6)[::-1] + [400 * self.MB], strand="-")
        state, interval, _warnings = evaluate_synteny(hits)
        self.assertEqual(state, "reverse")
        self.assertLess(interval.end - interval.start, self.MB)

    def test_no_dominant_locus_gives_no_interval(self):
        for far in (4, 3):
            with self.subTest(far=far):
                hits = self._hits(self._main(4) + self._main(far, start=300 * self.MB))
                state, interval, warnings = evaluate_synteny(hits)
                self.assertEqual((state, interval), ("split", None))
                self.assertIn("distant loci", " ".join(warnings))
        self.assertEqual(evaluate_synteny(self._hits([10 * self.MB, 400 * self.MB]))[:2], ("split", None))

    def test_ordinary_insertions_do_not_split_the_interval(self):
        # Source span 0.5 Mb: a gap up to the 1 Mb floor stays in one locus.
        hits = self._hits([10 * self.MB, 10_100_000, 11_000_000, 11_100_000, 11_200_000, 11_300_000])
        _state, interval, warnings = evaluate_synteny(hits)
        self.assertEqual((interval.start, interval.end), (10 * self.MB, 11_301_000))
        self.assertEqual(warnings, [])
        # Source span 20 Mb: a 15 Mb gap is still shorter than the source interval.
        hits = self._hits([10 * self.MB, 14 * self.MB, 29 * self.MB, 33 * self.MB, 37 * self.MB], step=5 * self.MB)
        self.assertEqual(evaluate_synteny(hits)[1].end, 37_001_000)
        self.assertEqual(anchor_contig_distribution(hits)["distant"], [])

    def test_distant_anchors_cap_confidence(self):
        hits = self._hits(self._main(5) + self._main(2, start=300 * self.MB))
        state, synteny, _warnings = evaluate_synteny(hits)
        marker = Interval("chr1", 10 * self.MB, 10_300_000, evidence="markers")
        fraction = anchor_contig_distribution(hits)["locus_fraction"]
        self.assertEqual(score_confidence(state, synteny, marker, None, hits, major_fraction=fraction)[0], "Medium")


class AnalysisTests(unittest.TestCase):
    def test_anchor_selection(self):
        genes = [Gene(f"g{i}", "c", i * 100, i * 100 + 20) for i in range(1, 11)]
        anchors = select_anchors(genes, 100, 1020, 500, Params())
        self.assertLessEqual(len(anchors), 16)
        self.assertIn("left-edge", {x.role for x in anchors})

    def test_synteny_forward_reverse_split(self):
        forward = [
            Hit(str(i), "A", i * 100, i * 100 + 10, "+", 100, 100, 1, "x", i * 90)
            for i in range(1, 6)
        ]
        state, interval, _warnings = evaluate_synteny(forward)
        self.assertEqual(state, "forward")
        self.assertEqual(interval.contig, "A")

        reverse = [
            Hit(str(i), "A", 1000 - i * 100, 1010 - i * 100, "-", 100, 100, 1, "x", i * 90)
            for i in range(1, 6)
        ]
        self.assertEqual(evaluate_synteny(reverse)[0], "reverse")

    def test_confidence(self):
        interval = Interval("A", 100, 500)
        hits = [Hit(str(i), "A", i, i + 1, "+", 100, 100) for i in range(5)]
        confidence, _reasons, _warnings = score_confidence(
            "forward", interval, Interval("A", 150, 450), None, hits
        )
        self.assertEqual(confidence, "High")

    def test_disagreeing_evidence_stays_separate_and_requires_review(self):
        synteny = Interval("chr1", 100, 200, evidence="synteny")
        marker = Interval("chr1", 500, 600, evidence="markers")
        hits = [
            Hit(str(i), "chr1", 100 + i, 101 + i, "+", 99, 100, source_start=i)
            for i in range(5)
        ]
        confidence, _reasons, warnings = score_confidence(
            "forward", synteny, marker, None, hits
        )
        self.assertEqual(confidence, "Manual check")
        self.assertEqual(len(combine_intervals(synteny, marker, None)), 2)
        self.assertIn("inconsistent", " ".join(warnings))


class MarkerIntervalTests(unittest.TestCase):
    """Unique markers split across target contigs must be surfaced, never silently dropped (#50)."""

    def _hits(self, rows):
        return [Hit(qid, contig, start, end, "+", 100, 100, 1, "x", start) for qid, contig, start, end in rows]

    def _anchor_hits(self, count):
        return [Hit(str(i), "chr1", 100 + i, 101 + i, "+", 100, 100) for i in range(count)]

    def test_same_contig_markers_keep_interval(self):
        hits = self._hits([("m1", "chr1", 100, 150), ("m2", "chr1", 200, 250)])
        interval, warnings, split = marker_interval(hits)
        self.assertIsNotNone(interval)
        self.assertEqual(interval.contig, "chr1")
        self.assertEqual(warnings, [])
        self.assertIsNone(split)

    def test_split_markers_warn_and_report_minority(self):
        hits = self._hits([("m1", "chr1", 100, 150), ("m2", "chr1", 200, 250), ("m3", "chr2", 300, 350)])
        interval, warnings, split = marker_interval(hits)
        self.assertIsNotNone(interval)
        self.assertEqual(interval.contig, "chr1")
        self.assertTrue(any("split" in w for w in warnings))
        self.assertIn("m3", " ".join(warnings))
        self.assertIn("chr2", " ".join(warnings))
        self.assertEqual(split["major_contig"], "chr1")
        self.assertEqual(split["major_count"], 2)
        self.assertEqual(split["total"], 3)
        self.assertEqual(split["minority"], [{"marker": "m3", "contig": "chr2"}])

    def test_split_markers_do_not_reach_high(self):
        hits = self._hits([("m1", "chr1", 100, 150), ("m2", "chr1", 200, 250), ("m3", "chr2", 300, 350)])
        interval, _warnings, split = marker_interval(hits)
        confidence, _reasons, warnings = score_confidence(
            "forward", Interval("chr1", 100, 500), interval, None, self._anchor_hits(5), marker_split=bool(split)
        )
        self.assertNotEqual(confidence, "High")
        self.assertTrue(any("split" in w for w in warnings))
        confidence = score_confidence(
            "forward", Interval("chr1", 100, 500), interval, None, self._anchor_hits(5), marker_split=False
        )[0]
        self.assertEqual(confidence, "High")

    def test_markers_on_different_contigs_stay_unavailable(self):
        hits = self._hits([("m1", "chr1", 100, 150), ("m2", "chr2", 200, 250)])
        interval, warnings, split = marker_interval(hits)
        self.assertIsNone(interval)
        self.assertTrue(any("different target contigs" in w for w in warnings))
        self.assertIsNotNone(split)


class OrientationTests(unittest.TestCase):
    """Preserve/validate interval orientation when reconciling independent evidence (#19)."""

    def _hits(self, count, strand="+"):
        return [
            Hit(str(i), "chr1", 100 + i, 101 + i, strand, 99, 100, source_start=i)
            for i in range(count)
        ]

    def test_reverse_synteny_plus_marker_stays_reverse(self):
        synteny = Interval("chr1", 100, 300, "-", "synteny")
        marker = Interval("chr1", 150, 250, ".", "markers")
        result = combine_intervals(synteny, marker, None)
        self.assertEqual(len(result), 1)
        self.assertEqual(result[0].strand, "-")

    def test_forward_synteny_plus_marker_stays_forward(self):
        synteny = Interval("chr1", 100, 300, "+", "synteny")
        marker = Interval("chr1", 150, 250, ".", "markers")
        result = combine_intervals(synteny, marker, None)
        self.assertEqual(result[0].strand, "+")

    def test_marker_only_unresolved_orientation(self):
        marker = Interval("chr1", 150, 250, ".", "markers")
        self.assertEqual(combine_intervals(None, marker, None)[0].strand, ".")
        _confidence, _reasons, warnings = score_confidence(
            "partial", None, marker, None, self._hits(5, ".")
        )
        self.assertIn("orientation", " ".join(warnings).lower())

    def test_opposite_synteny_and_liftover_conflict_not_high(self):
        synteny = Interval("chr1", 100, 300, "-", "synteny")
        liftover = Interval("chr1", 120, 280, "+", "liftover")
        confidence, _reasons, warnings = score_confidence(
            "reverse", synteny, None, liftover, self._hits(6)
        )
        self.assertEqual(confidence, "Manual check")
        self.assertIn("orientation", " ".join(warnings).lower())
        self.assertEqual(len(combine_intervals(synteny, None, liftover)), 2)

    def test_agreeing_informative_evidence_combines(self):
        synteny = Interval("chr1", 100, 300, "+", "synteny")
        liftover = Interval("chr1", 120, 280, "+", "liftover")
        confidence, _reasons, _warnings = score_confidence(
            "forward", synteny, None, liftover, self._hits(6)
        )
        self.assertEqual(confidence, "High")
        result = combine_intervals(synteny, None, liftover)
        self.assertEqual(len(result), 1)
        self.assertEqual(result[0].strand, "+")

    def test_non_overlapping_evidence_stays_separate(self):
        synteny = Interval("chr1", 100, 200, "+", "synteny")
        marker = Interval("chr1", 500, 600, ".", "markers")
        self.assertEqual(len(combine_intervals(synteny, marker, None)), 2)

    def test_orientation_audit_records_provenance(self):
        synteny = Interval("chr1", 100, 300, "-", "synteny")
        marker = Interval("chr1", 150, 250, ".", "markers")
        audit = orientation_audit(synteny, marker, None)
        self.assertEqual(audit["strand"], "-")
        self.assertEqual(audit["orientation_evidence"], ["synteny"])
        self.assertEqual(audit["uninformative_orientation_evidence"], ["markers"])
        self.assertFalse(audit["conflict"])


if __name__ == "__main__":
    unittest.main()
