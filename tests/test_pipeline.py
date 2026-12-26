import random
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))

from qtlift.pipeline import run_job


class AmbiguousReferenceTests(unittest.TestCase):
    """A reference folder with several FASTA/GFF files must block analysis (#47)."""

    def _genome(self, directory: Path, name: str, fasta_names: list[str], gff: bool = True):
        ref = directory / name
        ref.mkdir()
        for i, fasta_name in enumerate(fasta_names):
            (ref / fasta_name).write_text(">Chr1\n" + "ACGT" * 500 + f"\n{i}", encoding="ascii")
        if gff:
            (ref / "ann.gff3").write_text("##gff-version 3\nChr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n", encoding="ascii")

    def _payload(self, root: Path, **overrides):
        payload = {"job_id": "amb", "genome_root": str(root), "target_ref": "RefA", "source_ref": "RefB",
                   "contig": "Chr1", "start": 1, "end": 500, "peak": 250}
        payload.update(overrides)
        return payload

    def test_multiple_source_fasta_blocks_job(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self._genome(root, "RefA", ["a.fa"])
            self._genome(root, "RefB", ["b1.fa", "b2.fa"])
            with self.assertRaises(ValueError) as cm:
                run_job(self._payload(root), directory)
            message = str(cm.exception)
            self.assertIn("RefB", message)
            self.assertIn("FASTA", message)
            self.assertIn("b2.fa", message)

    def test_multiple_source_gff_blocks_job(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self._genome(root, "RefA", ["a.fa"])
            self._genome(root, "RefB", ["b.fa"])
            ref_b = root / "RefB"
            (ref_b / "ann2.gff").write_text("##gff-version 3\nChr1\t.\tgene\t1\t100\t.\t+\t.\tID=g2\n", encoding="ascii")
            with self.assertRaises(ValueError) as cm:
                run_job(self._payload(root), directory)
            message = str(cm.exception)
            self.assertIn("RefB", message)
            self.assertIn("GFF", message)
            self.assertIn("ann2.gff", message)


class PreflightTests(unittest.TestCase):
    """run_job must reject invalid inputs with clear ValueError messages, not raw
    KeyError/StopIteration, before any external tool is launched (#48)."""

    @classmethod
    def setUpClass(cls):
        from scripts.create_sample_data import main

        main()
        cls.root = ROOT / "sample_data" / "genomes"

    def _payload(self, **overrides):
        payload = {"job_id": "preflight", "genome_root": str(self.root), "target_ref": "RefA",
                   "source_ref": "RefB", "contig": "Chr1", "start": 100, "end": 850, "peak": 450}
        payload.update(overrides)
        return payload

    def _run(self, **overrides):
        with tempfile.TemporaryDirectory() as directory:
            run_job(self._payload(**overrides), directory)

    def test_unknown_source_reference_is_clean_error(self):
        with self.assertRaises(ValueError) as cm:
            self._run(source_ref="DeletedRef")
        self.assertIn("DeletedRef", str(cm.exception))
        self.assertNotIn("KeyError", str(cm.exception))

    def test_unknown_target_reference_is_clean_error(self):
        with self.assertRaises(ValueError) as cm:
            self._run(target_ref="RenamedRef")
        self.assertIn("RenamedRef", str(cm.exception))

    def test_unknown_contig_is_clean_error(self):
        with self.assertRaises(ValueError) as cm:
            self._run(contig="Chr99")
        self.assertIn("Chr99", str(cm.exception))
        self.assertNotIn("StopIteration", str(cm.exception))

    def test_interval_outside_contig_is_clean_error(self):
        with self.assertRaises(ValueError) as cm:
            self._run(start=1, end=5_000_000)
        self.assertIn("5000000", str(cm.exception))
        self.assertIn("Chr1", str(cm.exception))
        self.assertIn("RefB", str(cm.exception))

    def test_missing_source_gff_is_clean_error(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in ("RefA", "RefB"):
                (root / name).mkdir()
            (root / "RefA" / "a.fa").write_text(">Chr1\n" + "ACGT" * 1000 + "\n", encoding="ascii")
            (root / "RefB" / "b.fa").write_text(">Chr1\n" + "ACGT" * 1000 + "\n", encoding="ascii")
            payload = self._payload(genome_root=str(root))
            with self.assertRaises(ValueError) as cm:
                run_job(payload, directory)
            self.assertIn("RefB", str(cm.exception))
            self.assertIn("GFF", str(cm.exception))

    def test_unknown_target_contig_is_clean_error(self):
        with self.assertRaises(ValueError) as cm:
            self._run(target_contig="ChrX")
        self.assertIn("ChrX", str(cm.exception))


class SeqidPreflightTests(unittest.TestCase):
    """A source contig absent from the GFF must stop analysis with seqid examples (#49)."""

    def _write_genome(self, root: Path, name: str, gff_seqid: str = "Chr1"):
        ref = root / name
        ref.mkdir()
        (ref / "genome.fa").write_text(">Chr1\n" + "ACGT" * 500 + "\n", encoding="ascii")
        (ref / "ann.gff3").write_text(
            f"##gff-version 3\n{gff_seqid}\t.\tgene\t1\t100\t.\t+\t.\tID=g1\n"
            f"{gff_seqid}\t.\tCDS\t1\t100\t.\t+\t0\tParent=g1\n",
            encoding="utf-8",
        )

    def test_missing_gff_contig_stops_with_examples(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            self._write_genome(root, "RefA")
            self._write_genome(root, "RefB", gff_seqid="1")
            payload = {"job_id": "seqid", "genome_root": str(root), "target_ref": "RefA", "source_ref": "RefB",
                       "contig": "Chr1", "start": 1, "end": 500, "peak": 250}
            with self.assertRaises(ValueError) as cm:
                run_job(payload, directory)
            message = str(cm.exception)
            self.assertIn("Chr1", message)
            self.assertIn("RefB", message)
            self.assertIn("1", message)

    def test_matching_gff_contig_proceeds(self):
        from scripts.create_sample_data import main

        main()
        with tempfile.TemporaryDirectory() as directory:
            payload = {"job_id": "seqid-ok", "genome_root": str(ROOT / "sample_data" / "genomes"),
                       "target_ref": "RefA", "source_ref": "RefB",
                       "contig": "Chr1", "start": 100, "end": 850, "peak": 450}
            result = run_job(payload, directory)
            self.assertEqual(result["status"], "completed")


class DistantAnchorPipelineTests(unittest.TestCase):
    """One gene that moved far away on the same chromosome must not stretch the final interval."""

    def test_final_interval_ignores_a_relocated_gene(self):
        rng = random.Random(20261224)
        dna = lambda n: "".join(rng.choices("ACGT", k=n))
        genes = [dna(300) for _ in range(6)]
        source, target, rows = dna(500), dna(500), ["##gff-version 3"]
        for i, gene in enumerate(genes):
            start = len(source) + 1
            end = start + len(gene) - 1
            rows += [f"Chr1\t.\tgene\t{start}\t{end}\t.\t+\t.\tID=g{i}",
                     f"Chr1\t.\tmRNA\t{start}\t{end}\t.\t+\t.\tID=g{i}.t1;Parent=g{i}",
                     f"Chr1\t.\tCDS\t{start}\t{end}\t.\t+\t0\tID=g{i}.c;Parent=g{i}.t1"]
            source += gene + dna(500)
            target += (dna(300) if i == 5 else gene) + dna(500)
        main_end = len(target)
        target += dna(1000) * 2000 + genes[5] + dna(500)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory) / "genomes"
            for name, sequence in (("RefA", target), ("RefB", source)):
                (root / name).mkdir(parents=True)
                (root / name / "genome.fa").write_text(f">Chr1\n{sequence}\n", encoding="ascii")
                (root / name / "ann.gff3").write_text("\n".join(rows) + "\n", encoding="ascii")
            result = run_job({"job_id": "distant", "genome_root": str(root), "target_ref": "RefA", "source_ref": "RefB",
                              "contig": "Chr1", "start": 1, "end": len(source), "mapping_backend": "exact"}, directory)
        self.assertEqual(result["synteny_state"], "forward")
        self.assertLess(result["final"]["end"], main_end)
        self.assertEqual([x["anchor"] for x in result["synteny_anchor_distribution"]["distant"]], ["g5"])
        self.assertTrue(any("g5->Chr1" in w and "left out" in w for w in result["warnings"]))


class PipelineTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from scripts.create_sample_data import main

        main()
        cls.root = ROOT / "sample_data" / "genomes"

    @unittest.skipUnless(
        shutil.which("wsl.exe"),
        "asserts the WSL BLAST backend; unavailable on non-Windows CI",
    )
    def test_sample_pipeline(self):
        from scripts.create_sample_data import motif

        with tempfile.TemporaryDirectory() as directory:
            payload = {
                "job_id": "test",
                "genome_root": str(self.root),
                "target_ref": "RefA",
                "source_ref": "RefB",
                "contig": "Chr1",
                "start": 100,
                "end": 850,
                "peak": 450,
                "name": "test",
                "preset": "Standard",
                "mapping_backend": "wsl",
                "markers": {
                    "left": motif(1),
                    "peak": motif(4),
                    "right": motif(7),
                },
            }
            result = run_job(payload, directory)
            self.assertEqual(result["synteny_state"], "forward")
            self.assertIn(result["confidence"], ("High", "Medium"))
            self.assertTrue((Path(directory) / "test" / "report.html").exists())
            self.assertIn("Liftover", " ".join(result["warnings"]))
            self.assertEqual(result["effective_backend"], "wsl")


if __name__ == "__main__":
    unittest.main()
