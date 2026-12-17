"""Candidate selection and in-silico checks for annotated wheat transcript groups."""
from dataclasses import dataclass
from functools import lru_cache
from threading import Lock

from Bio.Seq import reverse_complement
import primer3

from utils.qpcr_data import backgrounds, iter_background

SETTINGS = {
    "PRIMER_MIN_SIZE": 18, "PRIMER_OPT_SIZE": 20, "PRIMER_MAX_SIZE": 24,
    "PRIMER_MIN_TM": 58.0, "PRIMER_OPT_TM": 60.0, "PRIMER_MAX_TM": 62.0,
    "PRIMER_PAIR_MAX_DIFF_TM": 1.5, "PRIMER_MIN_GC": 40, "PRIMER_MAX_GC": 65,
    "PRIMER_MAX_POLY_X": 4, "PRIMER_PRODUCT_SIZE_RANGE": [[80, 160]],
    "PRIMER_NUM_RETURN": 1600,
}
LOCK = Lock()  # primer3-py shares native state between Streamlit sessions
MAX_PRODUCT = 500


@dataclass(frozen=True)
class Candidate:
    mode: str
    forward: str
    reverse: str
    tm: tuple
    gc: tuple
    penalty: float
    products: tuple  # one entry per template: (start, end), zero based, end exclusive
    differences: tuple  # closest B/D primer pair, mismatches per primer
    junction_count: int
    markers: tuple = ()
    site_offsets: tuple = ()


def _starts(seq, oligo, limit):
    if not limit:
        i = seq.find(oligo)
        while i != -1:
            yield i, ()
            i = seq.find(oligo, i + 1)
        return
    # With k substitutions at least one of k+1 non-overlapping segments is exact.
    width = len(oligo) // (limit + 1)
    seen = set()
    for offset in range(0, (limit + 1) * width, width):
        seed = oligo[offset:offset + width]
        i = seq.find(seed, offset)
        while i >= 0:
            pos = i - offset
            if pos not in seen and pos + len(oligo) <= len(seq):
                seen.add(pos)
                diff = tuple(j for j, base in enumerate(oligo) if base != seq[pos + j])
                if len(diff) <= limit:
                    yield pos, diff
            i = seq.find(seed, i + 1)


def _products(seq, fwd, rev, sites, maximum=MAX_PRODUCT):
    # Evaluate both orientations in transcript coordinates.
    for left, right in ((fwd, rev), (rev, fwd)):
        for start, ld in sites(seq, left):
            for stop, rd in sites(seq, reverse_complement(right)):
                end = stop + len(right)
                if start + len(left) <= stop and end - start <= maximum:
                    terminal = any(i >= len(left) - 3 for i in ld) or any(i < 3 for i in rd)
                    diff = (len(ld), len(rd))
                    yield start, end, diff if left == fwd else diff[::-1], terminal, left == fwd


def _evaluate(templates, fwd, rev, mode, exact, approximate, limits, maximum):
    products, differences, junctions = [], [], 0
    for t in templates:
        if t.sub not in mode:
            # A lone mismatch or only internal mismatches can still give a B/D product.
            closest = None
            for _, _, diff, terminal, _ in _products(t.seq, fwd, rev, approximate, maximum):
                if sum(diff) < 2 or not terminal:
                    return None
                if closest is None or sum(diff) < sum(closest):
                    closest = diff
            products.append(None)
            differences.append(closest)
        else:
            hits = list(_products(t.seq, fwd, rev, exact, maximum))
            if len(hits) != 1:
                return None
            start, end, _, _, sense = hits[0]
            low, high = limits
            if not sense or not low <= end - start <= high or set(t.seq[start:end]) - set("ACGT"):
                return None
            junctions += any(start < j < end for j in t.junctions)
            products.append((start, end))
            differences.append(None)
    return tuple(products), tuple(differences), junctions


def _priority(pair):
    sizes = [x[1] - x[0] for x in pair.products if x]
    separation = min((sum(d) if d else 4 for d in pair.differences), default=4)
    return (max(sizes) - min(sizes), -separation, -pair.junction_count, pair.penalty)


def primer_settings(assay):
    if assay == "Hi-TOM":
        return {**SETTINGS, "PRIMER_MAX_SIZE":22, "PRIMER_PRODUCT_SIZE_RANGE":[[150,200],[100,300]],
                "PRIMER_MAX_GC":75, "PRIMER_MAX_TM":66, "PRIMER_PAIR_MAX_DIFF_TM":3.0}
    if assay == "gDNA":
        return {**SETTINGS, "PRIMER_PRODUCT_SIZE_RANGE":[[150,500]]}
    return SETTINGS


def background_limit(templates, assay):
    if assay in ("CDS", "region"):
        return max(1000, 2 * max((t.window or (0,len(t.seq)))[1] -
                                 (t.window or (0,len(t.seq)))[0] for t in templates))
    return MAX_PRODUCT if assay == "RT-qPCR" else 1000


def boundary_settings(templates):
    ref = templates[0]
    a,b = ref.target
    lo,hi = ref.window or (0,len(ref.seq))
    low,high = b-a,hi-lo
    return {**SETTINGS, "PRIMER_PRODUCT_SIZE_RANGE":[[max(36,low), high]]}


def boundary_candidates(templates, anchor):
    """Search from exact boundaries out, never shorten the requested interval."""
    if not templates or len({t.cultivar for t in templates}) != len(templates):
        raise ValueError("每个品种须指定一个目标。")
    for t in templates:
        lo,hi = t.window or (0,len(t.seq))
        if (t.sub != anchor or not t.target or not 0 <= lo <= t.target[0] < t.target[1] <= hi <= len(t.seq)
                or set(t.seq[slice(*t.target)]) - set("ACGT")):
            raise ValueError("目标区间不完整或含不确定碱基。")
    ref = templates[0]
    a,b = ref.target
    lo,hi = ref.window or (0,len(ref.seq))
    settings = boundary_settings(templates)
    low,high = settings["PRIMER_PRODUCT_SIZE_RANGE"][0]
    if low > high:
        return []
    @lru_cache(maxsize=4096)
    def exact(seq, oligo):
        return tuple(_starts(seq,oligo,0))

    pool = {}
    reach = max(a-lo,hi-b)
    for distance in sorted({0, min(12,reach),min(50,reach),reach}):
        left, right = max(lo,a-distance), min(hi,b+distance)
        if right-left < low:
            continue
        seq = {"SEQUENCE_TEMPLATE":ref.seq[left:right]}
        if left == a:
            seq["SEQUENCE_FORCE_LEFT_START"] = 0
        if right == b:
            seq["SEQUENCE_FORCE_RIGHT_START"] = right-left-1
        # Only the outer ends may enter flanking sequence. Primers may overlap the target.
        size = settings["PRIMER_MAX_SIZE"]
        rmin = max(0,b-left-size)
        seq["SEQUENCE_PRIMER_PAIR_OK_REGION_LIST"] = [[0,min(right-left,a-left+size),rmin,right-left-rmin]]
        with LOCK:
            raw = primer3.bindings.design_primers(seq, settings)
        for l,r,p in zip(raw["PRIMER_LEFT"],raw["PRIMER_RIGHT"],raw["PRIMER_PAIR"]):
            fwd,rev = l["SEQUENCE"],r["SEQUENCE"]
            if (fwd,rev) in pool or l["COORDS"][0]+left>a or r["COORDS"][0]+left+1<b:
                continue
            locs, extra = [], []
            for t in templates:
                x,y = t.target
                u,v = t.window or (0,len(t.seq))
                hits = list(_products(t.seq,fwd,rev,exact,len(t.seq)))
                if len(hits)!=1:
                    break
                i,j,_,_,sense = hits[0]
                if not sense or not u<=i<=x<y<=j<=v or set(t.seq[i:j])-set("ACGT"):
                    break
                locs.append((i,j))
                extra.append((x-i,j-y))
            else:
                cand = Candidate(anchor,fwd,rev,(l["TM"],r["TM"]),(l["GC_PERCENT"],r["GC_PERCENT"]),
                                 p["PENALTY"],tuple(locs),(None,)*len(locs),0)
                rank = (max((x>0)+(y>0) for x,y in extra),sum(x+y for x,y in extra),cand.penalty)
                pool[fwd,rev] = (rank,cand)
    # Give alternative boundary positions room in the full-background batch.
    ranked = [c for _,c in sorted(pool.values(),key=lambda item:item[0])]
    return _diverse_batch(ranked)


def _diverse_batch(ranked):
    """Reserve slots for different ends, then restore the original preference order."""
    if len(ranked) <= 16:
        return ranked
    selected = set(range(4))
    left = {p.products[0][0] for p in ranked[:4]}
    right = {p.products[0][1] for p in ranked[:4]}
    for both in (True,False):
        for i,p in enumerate(ranked):
            a,b = p.products[0]
            if (a not in left and b not in right) or (not both and (a not in left or b not in right)):
                left.add(a)
                right.add(b)
                selected.add(i)
                if len(selected)==16:
                    return [ranked[j] for j in sorted(selected)]
    for i in range(16):
        if len(selected)<16:
            selected.add(i)
    return [ranked[j] for j in sorted(selected)]


def candidates(templates, modes, assay="RT-qPCR", anchor="A", coordinate=None, diverse=False):
    if assay in ("CDS","region"):
        if tuple(modes)!=(anchor,):
            raise ValueError("指定区间只允许单一目标。")
        return boundary_candidates(templates,anchor)
    if assay=="RT-qPCR" and len(modes)>1:
        return [p for m in modes for p in candidates(templates,(m,),assay,anchor if m=="ABD" else m,diverse=diverse)]
    for cultivar in {t.cultivar for t in templates}:
        if not set("".join(modes)) <= {t.sub for t in templates if t.cultivar == cultivar}:
            raise ValueError("缺少完整的 ABD 模板，无法检查特异性。")
    if any(set(t.seq) - set("ACGT") for t in templates):
        raise ValueError("同源序列包含不确定碱基，无法可靠判别特异性。")
    if assay=="RT-qPCR" and modes[0]!="ABD":
        anchor = modes[0]
    reference = min((t for t in templates if t.sub == anchor), key=lambda t: len(t.seq))
    settings = primer_settings(assay)
    limits = settings["PRIMER_PRODUCT_SIZE_RANGE"][-1]
    maximum = MAX_PRODUCT if assay == "RT-qPCR" else 1000
    sequence = {"SEQUENCE_TEMPLATE": reference.seq}
    if assay == "Hi-TOM":
        from utils.hitom import site_context, evidence
        if {t.cultivar for t in templates} != {"FLD"}:
            raise ValueError("Hi-TOM 仅使用 Fielder。")
        if tuple(modes) != ("ABD",) or not coordinate:
            raise ValueError("Hi-TOM 需要 ABD 合测及实际检测位点。")
        reference = next(t for t in templates if t.sub == anchor)
        context = site_context(templates, reference, coordinate)
        sequence = {"SEQUENCE_TEMPLATE": reference.seq, "SEQUENCE_TARGET": [context[0],context[1]-context[0]]}
        # Keep variable positions available as evidence inside the amplicon but
        # exclude them from the primer binding sites in this three-copy assay.
        start, stop = max(0,context[1]-300), min(len(reference.seq),context[0]+300)
        sequence["SEQUENCE_INCLUDED_REGION"] = [start,stop-start]
        variable = [j for j in range(start,stop) if any(
            m[j] < 0 or t.seq[m[j]] != reference.seq[j] for t,m in zip(templates,context[2]))]
        if variable:
            sequence["SEQUENCE_EXCLUDED_REGION"] = [[j,1] for j in variable]
    with LOCK:
        raw = primer3.bindings.design_primers(sequence, settings)

    @lru_cache(maxsize=32000)
    def exact(seq, oligo):
        return tuple(_starts(seq, oligo, 0))

    @lru_cache(maxsize=32000)
    def approximate(seq, oligo):
        return tuple(_starts(seq, oligo, 2))

    pool = {mode: [] for mode in modes}
    for left, right, pair in zip(raw["PRIMER_LEFT"], raw["PRIMER_RIGHT"], raw["PRIMER_PAIR"]):
        fwd, rev = left["SEQUENCE"], right["SEQUENCE"]
        for mode in modes:
            result = _evaluate(templates, fwd, rev, mode, exact, approximate, limits, maximum)
            if result:
                extra = ()
                if assay == "Hi-TOM":
                    extra = evidence(templates, context, result[0], len(fwd), len(rev))
                    if not extra:
                        continue
                pool[mode].append(Candidate(mode, fwd, rev, (left["TM"], right["TM"]),
                                            (left["GC_PERCENT"], right["GC_PERCENT"]),
                                            pair["PENALTY"], *result, *extra))
    selected = []
    for group in pool.values():
        used = set()
        def priority(item):
            if assay == "Hi-TOM":
                outside = any(not 150 <= b-a <= 200 for a,b in item.products)
                return outside, -len(item.markers), _priority(item)
            return (any(item.differences), _priority(item)) if diverse else _priority(item)
        ranked = sorted(group,key=priority)
        if assay=="Hi-TOM":
            selected.extend(_diverse_batch(ranked))
            continue
        if diverse and assay=="RT-qPCR":
            # Avoid spending the entire transcriptome search on adjacent variants of one site.
            by_region = {}
            for item in ranked:
                start = next(loc[0] for loc in item.products if loc)
                by_region.setdefault(start//80,item)
            ranked = list(by_region.values()) + ranked
        for item in ranked:
            if item.forward in used or item.reverse in used:
                continue
            selected.append(item)
            used.update((item.forward, item.reverse))
            if len(used) >= (32 if diverse and assay=="RT-qPCR" else 10):
                break
    return selected


def _paired(seq, left, right):
    i = seq.find(left)
    while i >= 0:
        if seq.find(right, i + len(left), i + MAX_PRODUCT) >= 0:
            return True
        i = seq.find(left, i + 1)
    return False


def screen(templates, pool):
    """Exclude additional exact paired hits from the selected reference collections."""
    if not pool:
        return [], 0, {}
    excluded = {t.tx for t in templates}
    checks = [(p.forward, reverse_complement(p.reverse), p.reverse, reverse_complement(p.forward)) for p in pool]
    hits = {}
    count = 0
    for tx, seq in iter_background(backgrounds({t.cultivar for t in templates})):
        count += 1
        if tx in excluded:
            continue
        for i, (fwd, rc_rev, rev, rc_fwd) in enumerate(checks):
            if i not in hits and (_paired(seq, fwd, rc_rev) or _paired(seq, rev, rc_fwd)):
                hits[i] = tx
    return [p for i, p in enumerate(pool) if i not in hits], count, hits
