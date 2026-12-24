from __future__ import annotations

from collections import Counter

from Bio.Seq import Seq

from .genomes import sequence_slice
from .models import Gene, Hit, Interval, Params

# A major target contig must hold at least this fraction of unique anchor hits before a
# synteny interval is built at all; High confidence additionally requires the major to
# dominate beyond this so a split anchor set cannot overstate the result.
SYNTENY_MAJOR_MIN_FRACTION = 0.6
HIGH_MAJOR_FRACTION = 0.8
# Neighbouring anchors on the target are treated as separate loci when the gap between them is
# longer than the whole source span covered by the anchors, and at least this long. The floor
# keeps ordinary insertions inside a short interval from splitting it.
DISTANT_ANCHOR_MIN_GAP = 1_000_000


def select_anchors(genes: list[Gene], start: int, end: int, peak: int | None, params: Params) -> list[Gene]:
    if not genes:
        return []
    genes = sorted(genes, key=lambda g: g.start)
    selected: dict[str, Gene] = {}
    def add(gene, role):
        if gene.id not in selected:
            gene.role = role
            selected[gene.id] = gene
    # The two interval boundaries and the peak gene are always kept so orientation is
    # anchored. Internal anchors are then driven by a minimum genomic separation
    # (anchor_spacing_mb): walk genes left-to-right and keep one only when it lies at least
    # `spacing` from the previously kept anchor. There is no upper cap — a wider interval
    # simply yields proportionally more anchors.
    add(genes[0], "left-edge")
    add(genes[-1], "right-edge")
    center = peak if peak is not None else (start + end) // 2
    add(min(genes, key=lambda g: abs((g.start + g.end)//2 - center)), "peak")
    span = max(1, end - start)

    def greedy(separation: float) -> list[Gene]:
        picks: list[Gene] = []
        last: float | None = None
        for gene in genes:
            mid = (gene.start + gene.end) // 2
            if last is None or mid - last >= separation:
                picks.append(gene)
                last = mid
        return picks

    spacing = params.anchor_spacing_mb * 1_000_000 if params.anchor_spacing_mb and params.anchor_spacing_mb > 0 else span
    picks = greedy(spacing)
    # Guarantee a floor so short or gene-sparse intervals still get a usable result: if the
    # spacing yields fewer than min_anchors, spread that many genes evenly across the interval
    # (bounded by how many genes actually exist).
    target = min(params.min_anchors, len(genes))
    if len(picks) < target:
        step = (len(genes) - 1) / (target - 1) if target > 1 else 0
        picks = [genes[round(i * step)] for i in range(target)]
    for gene in picks:
        add(gene, "internal")
    return sorted(selected.values(), key=lambda g: g.start)


def exact_hits(query_id: str, sequence: str, target_fasta: str, contigs: list[dict], source_start: int | None = None, target_contig: str | None = None) -> list[Hit]:
    hits: list[Hit] = []
    reverse = str(Seq(sequence).reverse_complement())
    for item in contigs:
        if target_contig and item["name"] != target_contig:
            continue
        target = sequence_slice(target_fasta, item["name"], 1, item["length"])
        for strand, needle in (("+", sequence), ("-", reverse)):
            pos = target.find(needle)
            while pos >= 0:
                hits.append(Hit(query_id, item["name"], pos+1, pos+len(needle), strand, 100.0, 100.0, method="exact-fallback", source_start=source_start))
                pos = target.find(needle, pos+1)
    for hit in hits: hit.hit_count = len(hits)
    return hits


def _contig_distribution(unique: list[Hit], query_label: str) -> dict:
    counts = Counter(hit.contig for hit in unique)
    ranked = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    maximum = ranked[0][1]
    leaders = [contig for contig, count in ranked if count == maximum]
    major = leaders[0] if len(leaders) == 1 else None
    minority = sorted((h for h in unique if counts[h.contig] < maximum),
                      key=lambda h: (h.contig, h.query_id))
    return {"major_contig": major, "major_count": maximum if major is not None else None,
            "major_fraction": round(maximum / len(unique), 3) if major is not None else None,
            "tied_contigs": leaders if major is None else [], "total": len(unique),
            "contigs": [{"contig": c, "count": n} for c, n in ranked],
            "minority": [{query_label: h.query_id, "contig": h.contig} for h in minority]}


def _target_loci(unique: list[Hit], major: str) -> list[list[Hit]]:
    """Group the unique anchors on the major contig into loci, largest first. One stray hit far
    away on the same chromosome would otherwise stretch the interval to reach it."""
    rows = sorted((h for h in unique if h.contig == major), key=lambda h: (h.start, h.end, h.query_id))
    sources = [h.source_start for h in unique if h.source_start is not None]
    if len(sources) < 2:
        return [rows]
    limit = max(DISTANT_ANCHOR_MIN_GAP, max(sources) - min(sources))
    loci = [[rows[0]]]
    reach = rows[0].end
    for hit in rows[1:]:
        if hit.start - reach > limit:
            loci.append([])
        loci[-1].append(hit)
        reach = max(reach, hit.end)
    return sorted(loci, key=lambda locus: (-len(locus), locus[0].start))


def anchor_contig_distribution(hits: list[Hit]) -> dict | None:
    """Contig counts of the unique anchors, plus the anchors on the major contig that lie far from
    the main locus (`distant`) and the share of all unique anchors in that locus."""
    unique = [h for h in hits if h.hit_count == 1]
    if not unique:
        return None
    distribution = _contig_distribution(unique, "anchor")
    major = distribution["major_contig"]
    loci = _target_loci(unique, major) if major is not None else []
    distribution["distant"] = [{"anchor": h.query_id, "contig": h.contig, "start": h.start, "end": h.end}
                               for locus in loci[1:] for h in locus]
    distribution["locus_fraction"] = round(len(loci[0]) / len(unique), 3) if loci else None
    return distribution


def _tie_warning(distribution: dict) -> str:
    count = distribution["contigs"][0]["count"]
    names = ", ".join(distribution["tied_contigs"])
    return f"Tied target contigs (each {count}): {names}. / 最多ヒットが同数のため、この証拠から区間を推定できません。"


def evaluate_synteny(hits: list[Hit]) -> tuple[str, Interval | None, list[str]]:
    usable = [h for h in hits if h.hit_count == 1]
    if len(usable) < 2:
        return "failed", None, ["Too few unique anchor hits to infer synteny."]
    distribution = _contig_distribution(usable, "anchor")
    major = distribution["major_contig"]
    if major is None:
        return "split", None, [_tie_warning(distribution)]
    if distribution["major_count"] < len(usable) * SYNTENY_MAJOR_MIN_FRACTION:
        return "split", None, ["Anchor hits are split across target contigs."]
    loci = _target_loci(usable, major)
    distant = [h for locus in loci[1:] for h in locus]
    distant_names = ", ".join(f"{h.query_id}->{h.contig}:{h.start:,}-{h.end:,}" for h in distant[:5])
    if distant and (len(loci[0]) == len(loci[1]) or len(loci[0]) < len(usable) * SYNTENY_MAJOR_MIN_FRACTION):
        return "split", None, [f"Anchor hits are split across distant loci on {major}, so no interval was inferred: {distant_names}. / 同じ配列上の離れた位置にアンカーが分かれているため、区間を推定できません。"]
    major_hits = sorted(loci[0], key=lambda h: h.source_start or 0)
    coords = [(h.start+h.end)//2 for h in major_hits]
    inc = sum(b > a for a,b in zip(coords, coords[1:])); dec = sum(b < a for a,b in zip(coords, coords[1:]))
    total = max(1, len(coords)-1)
    if inc/total >= .8: state, strand = "forward", "+"
    elif dec/total >= .8: state, strand = "reverse", "-"
    else: state, strand = "partial", "."
    warnings = [] if state in ("forward", "reverse") else ["Anchor order is only partially collinear."]
    if distant:
        warnings.append(f"{len(distant)} of {len(usable)} unique anchor hits lie far from the main locus on {major} and were left out of the synteny interval: {distant_names}. / 主な位置から離れたアンカーを区間から除きました。")
    minority = [h for h in usable if h.contig != major]
    if minority:
        names = ", ".join(f"{h.query_id}->{h.contig}" for h in minority[:5])
        warnings.append(f"{len(minority)} of {len(usable)} unique anchor hits lie outside the major contig {major}: {names}.")
    return state, Interval(major, min(h.start for h in major_hits), max(h.end for h in major_hits), strand, "synteny"), warnings


def _marker_split_message(split: dict) -> str:
    names = ", ".join(f"{x['marker']}->{x['contig']}" for x in split["minority"][:5])
    return f"Unique marker hits are split across target contigs: {split['major_count']}/{split['total']} on {split['major_contig']}; minority: {names}."


def marker_interval(hits: list[Hit]) -> tuple[Interval | None, list[str], dict | None]:
    """Interval from uniquely mapped markers on their most common target contig. Unique markers
    that map elsewhere are never silently dropped: the split detail is returned (and surfaced
    as a warning) so confidence stays honest."""
    unique = [h for h in hits if h.hit_count == 1]
    if len(unique) < 2:
        return None, ["Fewer than two uniquely mapped markers; marker interval unavailable."], None
    distribution = _contig_distribution(unique, "marker")
    major = distribution["major_contig"]
    if major is None:
        return None, ["Unique marker hits occur on different target contigs. " + _tie_warning(distribution)], distribution
    split = distribution if len(distribution["contigs"]) > 1 else None
    rows = [h for h in unique if h.contig == major]
    warnings = [_marker_split_message(split)] if split else []
    return Interval(major, min(h.start for h in rows), max(h.end for h in rows), ".", "markers"), warnings, split


def reconcile_orientation(intervals: list[Interval]) -> dict:
    """Reconcile the strand of a set of evidence intervals. An informative +/- strand always
    beats an uninformative '.', informative strands that disagree are flagged as a conflict, and
    the result is '.' only when no evidence establishes orientation."""
    informative = [x for x in intervals if x.strand in ("+", "-")]
    strands = {x.strand for x in informative}
    conflict = len(strands) > 1
    return {
        "strand": "." if conflict or not strands else next(iter(strands)),
        "orientation_evidence": sorted({x.evidence for x in informative if x.evidence}),
        "uninformative_orientation_evidence": sorted({x.evidence for x in intervals if x.strand not in ("+", "-") and x.evidence}),
        "conflict": conflict,
    }


def orientation_audit(synteny: Interval | None, marker: Interval | None, liftover: Interval | None) -> dict:
    """Auditable record of how the reported orientation was determined across evidence classes."""
    return reconcile_orientation([x for x in (synteny, marker, liftover) if x])


def score_confidence(synteny_state: str, synteny: Interval | None, marker: Interval | None, liftover: Interval | None, anchor_hits: list[Hit], major_fraction: float | None = None, marker_split: bool = False) -> tuple[str, list[str], list[str]]:
    reasons, warnings = [], []
    if major_fraction is not None and major_fraction < HIGH_MAJOR_FRACTION:
        warnings.append(f"Unique anchor hits are spread across target contigs or distant loci (major fraction {major_fraction:.0%}); confidence is capped below High.")
    if marker_split:
        warnings.append("Marker evidence is split across target contigs and does not support High confidence.")
    evidence = [x for x in (synteny, marker, liftover) if x]
    oriented = [x for x in evidence if x.strand in ("+", "-")]
    unique = sum(h.hit_count == 1 for h in anchor_hits)
    if synteny_state in ("split", "failed"):
        return "Manual check", [f"Synteny state is {synteny_state}."], ["Mapping requires manual review."]
    agree = False
    if len(evidence) >= 2:
        contigs = {x.contig for x in evidence}
        agree = len(contigs) == 1 and max(x.start for x in evidence) <= min(x.end for x in evidence)
        if not agree:
            warnings.append("Marker/synteny/liftover intervals are inconsistent.")
            return "Manual check", ["Independent evidence intervals disagree and must be reviewed separately."], warnings
        if len({x.strand for x in oriented}) > 1:
            detail = ", ".join(f"{x.evidence or 'evidence'} {x.strand}" for x in oriented)
            warnings.append(f"Conflicting orientation evidence: {detail}; intervals retained separately.")
            return "Manual check", ["Independent evidence overlaps but disagrees on orientation and cannot be combined."], warnings
    if evidence and not oriented:
        warnings.append("Orientation is unresolved: no strand-informative evidence; the interval strand is reported as '.'.")
    if synteny_state in ("forward", "reverse") and unique >= 4 and len(evidence) >= 2 and agree and (major_fraction is None or major_fraction >= HIGH_MAJOR_FRACTION) and not marker_split:
        confidence = "High"; reasons.append("At least two evidence classes agree with four or more unique collinear anchors.")
    elif synteny and unique >= 3 and synteny_state in ("forward", "reverse", "partial"):
        confidence = "Medium"; reasons.append("A coherent anchor interval is supported, but independent evidence is limited.")
    elif evidence:
        confidence = "Low"; reasons.append("Only sparse or partially consistent evidence is available.")
    else:
        confidence = "Manual check"; reasons.append("No defensible target interval was produced.")
    return confidence, reasons, warnings


def combine_intervals(synteny: Interval | None, marker: Interval | None, liftover: Interval | None) -> list[Interval]:
    available = [x for x in (liftover, marker, synteny) if x]
    grouped: dict[str, list[Interval]] = {}
    for item in available: grouped.setdefault(item.contig, []).append(item)
    result: list[Interval] = []
    for contig, rows in grouped.items():
        if len(rows) == 1:
            result.append(rows[0]); continue
        overlap_start, overlap_end = max(x.start for x in rows), min(x.end for x in rows)
        orient = reconcile_orientation(rows)
        # Merge only when the intervals overlap AND their informative orientations agree; an
        # uninformative '.' never overwrites a +/- strand, and a real orientation conflict keeps
        # the evidence intervals separate instead of flattening it into one.
        if overlap_start <= overlap_end and not orient["conflict"]:
            result.append(Interval(contig, overlap_start, overlap_end, orient["strand"], "+".join(x.evidence for x in rows)))
        else:
            result.extend(rows)
    # The pipeline takes candidates[0] as the final interval, so order deterministically —
    # most evidence classes first, then widest span, then contig/start — rather than leaving it
    # to dict-insertion order.
    result.sort(key=lambda iv: (-len(iv.evidence.split("+")) if iv.evidence else 0, -(iv.end - iv.start), iv.contig, iv.start))
    return result
