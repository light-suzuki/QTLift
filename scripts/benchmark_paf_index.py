"""Time synthetic interval queries in separate workers so peak RSS is per phase."""
from __future__ import annotations

import argparse
import gzip
import json
import multiprocessing
import statistics
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "backend"))

from qtlift import liftover, paf_index


def peak_mib():
    if sys.platform == "win32":
        try:
            import psutil  # Optional, benchmark only.
        except ImportError:
            return None
        return psutil.Process().memory_info().peak_wset / 2**20
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (2**20 if sys.platform == "darwin" else 1024)


def measure(paf, queries, phase):
    # Each phase owns its Python process. Fail visibly if an indexed query fell back.
    if phase == "scan":
        liftover.overlapping_rows = paf_index._scan
    else:
        def unexpected_scan(*args):
            raise RuntimeError("Indexed benchmark fell back to a full scan")
        paf_index._scan = unexpected_scan
    times, results = [], []
    for query in queries:
        started = perf_counter()
        results.append(liftover.lift_interval(paf, *query))
        times.append((perf_counter() - started) * 1000)
    return {"median_ms": statistics.median(times), "peak_rss_mib": peak_mib()}, results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--blocks", type=int, default=250000)
    parser.add_argument("--queries", type=int, default=8)
    args = parser.parse_args()
    if args.blocks < 8 or args.queries < 1:
        parser.error("need at least 8 blocks and 1 query")
    with tempfile.TemporaryDirectory() as directory:
        paf = Path(directory) / "synthetic.paf.gz"
        length = (args.blocks + 7) // 8 * 1000
        with gzip.open(paf, "wt", compresslevel=1) as handle:
            for i in range(args.blocks):
                chrom, pos = i % 8, (i // 8) * 1000
                handle.write(f"q{chrom}\t{length}\t{pos}\t{pos+1000}\t+\tt{chrom}\t{length}\t"
                             f"{pos}\t{pos+1000}\t995\t1000\t60\tcg:Z:1000M\n")
        queries = []
        for i in range(args.queries):
            start = 1 + (i + 1) * length // (args.queries + 1)
            queries.append((f"q{i%8}", start, min(length, start + 5000)))
        report = {**vars(args), "paf_bytes": paf.stat().st_size}
        outputs = {}
        for phase in ("scan", "first_query_including_build", "reuse"):
            cases = queries[:1] if phase == "first_query_including_build" else queries
            with ProcessPoolExecutor(max_workers=1, mp_context=multiprocessing.get_context("spawn")) as pool:
                report[phase], outputs[phase] = pool.submit(measure, paf, cases, phase).result()
        report["index_bytes"] = Path(str(paf) + ".sqlite3").stat().st_size
        report["parity"] = outputs["scan"] == outputs["reuse"] and outputs["scan"][:1] == outputs["first_query_including_build"]
        print(json.dumps(report, indent=2))
        if not report["parity"]:
            raise SystemExit("Indexed and scanned intervals or warnings differ")


if __name__ == "__main__":
    main()
