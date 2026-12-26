"""Disk-backed PAF overlap queries. The compressed alignment remains authoritative."""
from __future__ import annotations

import gzip
import sqlite3
import stat
import tempfile
from contextlib import closing
from pathlib import Path

_BLOCKS = "CREATE TABLE blocks (source TEXT, qs INTEGER, qe INTEGER, target TEXT, record TEXT)"
_BY_START = "CREATE INDEX by_start ON blocks(source, qs, qe)"
_SPANS = "CREATE TABLE spans (source TEXT PRIMARY KEY, longest INTEGER)"
_METADATA = "CREATE TABLE metadata (identity TEXT)"


def _rows(paf: Path):
    with gzip.open(paf, "rt", encoding="utf-8") as handle:
        for line in handle:
            # Projection uses only the 12 mandatory fields, not the potentially huge CIGAR.
            row = line.rstrip().split("\t", 12)[:12]
            if len(row) < 12:
                continue
            for col in (0, 5):
                if row[col].startswith("QTLIFT|"):
                    row[col], offset = row[col].removeprefix("QTLIFT|").rsplit("|", 1)
                    for i in (col + 2, col + 3):
                        row[i] = str(int(row[i]) + int(offset))
            yield row


def _scan(paf: Path, source: str, start: int, end: int, target: str | None):
    return [r for r in _rows(paf) if r[0] == source and (not target or r[5] == target)
            and max(start, int(r[2]) + 1) <= min(end, int(r[3]))]


def _identity(paf: Path) -> str:
    # QTLift's PAF path already includes the FASTA pair fingerprint. Also invalidate
    # on replacement of the PAF itself, even if its name and size are unchanged.
    stat = paf.stat()
    return f"v1|{paf.resolve()}|{stat.st_size}|{stat.st_mtime_ns}|{stat.st_ino}|{stat.st_ctime_ns}"


def _snapshot(index: Path):
    try:
        info = index.lstat()
    except FileNotFoundError:
        return None
    if not stat.S_ISREG(info.st_mode):
        raise OSError("Not a regular index file")
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


def _build(paf: Path, index: Path, identity: str, previous) -> None:
    with tempfile.TemporaryDirectory(dir=index.parent) as staging:
        tmp = Path(staging) / "blocks.sqlite3"
        with closing(sqlite3.connect(tmp)) as db, db:
            db.execute(_BLOCKS)
            db.executemany("INSERT INTO blocks VALUES (?,?,?,?,?)", (
                (r[0], int(r[2]), int(r[3]), r[5], "\t".join(r)) for r in _rows(paf)
            ))
            db.execute(_BY_START)
            db.execute(_SPANS)
            db.execute("INSERT INTO spans SELECT source, max(qe - qs) FROM blocks GROUP BY source")
            db.execute(_METADATA)
            db.execute("INSERT INTO metadata VALUES (?)", (identity,))
        if _identity(paf) != identity:
            raise OSError("PAF changed during indexing")
        if previous is None:
            # Atomic create without overwriting a file that appeared during the scan.
            index.hardlink_to(tmp)
        elif _snapshot(index) == previous:
            tmp.replace(index)
        else:
            raise OSError("Index changed during indexing")


def _query(index: Path, identity: str, source: str, start: int, end: int, target: str | None):
    with closing(sqlite3.connect(index.absolute().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        # Existing v1 indexes have no application ID. Require their exact schema
        # and a fingerprint for this PAF before allowing a stale index rebuild.
        schema = {sql for sql, in db.execute("SELECT sql FROM sqlite_schema WHERE sql IS NOT NULL")}
        if schema != {_BLOCKS, _BY_START, _SPANS, _METADATA}:
            raise ValueError("Unrecognized index schema")
        [(stored,)] = db.execute("SELECT identity FROM metadata LIMIT 2")
        fields = stored.rsplit("|", 4) if isinstance(stored, str) else []
        if (len(fields) != 5 or fields[0] != identity.rsplit("|", 4)[0]
                or not all(field.isdecimal() for field in fields[1:])):
            raise ValueError("Unrecognized index identity")
        if stored != identity:
            return None
        span = db.execute("SELECT longest FROM spans WHERE source=?", (source,)).fetchone()
        if not span:
            return []
        # PAF spans are [qs, qe), user coordinates are 1-based inclusive. Bound
        # the start search on both sides and preserve input order for tied groups.
        rows = db.execute("""
            SELECT record FROM blocks
            WHERE source=? AND qs BETWEEN ? AND ? AND qe>=? AND qe>qs
                  AND (? IS NULL OR target=?)
            ORDER BY rowid
        """, (source, start - span[0], end - 1, start, target or None, target))
        return [record.split("\t") for record, in rows]


def overlapping_rows(paf: Path, source: str, start: int, end: int, target: str | None) -> list[list[str]]:
    if end < start:
        return []
    index = paf.with_name(paf.name + ".sqlite3")
    identity = _identity(paf)
    try:
        previous = _snapshot(index)
        result = None if previous is None else _query(index, identity, source, start, end, target)
        if result is None:
            _build(paf, index, identity, previous)
            result = _query(index, identity, source, start, end, target)
        if result is not None and _identity(paf) == identity:
            return result
    except (OSError, sqlite3.Error, OverflowError, ValueError):
        # Read-only caches, busy files and unsupported coordinates can still be scanned.
        pass
    return _scan(paf, source, start, end, target)
