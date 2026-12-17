"""Measurement rules for the 2025-06-13 Hi-TOM guide, restricted to the local wheat triads."""
from itertools import combinations

from Bio import Align
from Bio.Seq import reverse_complement

BRIDGES = ("ggagtgagtacggtgtgc", "gagttggatgctggatgg")
READABLE = 113  # guide FAQ 1: 123 usable positions minus ~10 low-quality positions
SCREENSHOT = "GGGCCGCCGAGCCTGGCGACGGCGTGCACGAAGCGGTCGTGGAGGTCCGGCGTCC"
SCREENSHOT_REGION = SCREENSHOT[:12] + "[" + SCREENSHOT[12:44] + "]" + SCREENSHOT[44:]


def locate(t, text):
    """Accept a 1-based genomic position/range or a marked sequence in either orientation."""
    import re
    text = "".join(text.upper().split()).replace(",", "")
    match = re.fullmatch(r"(\d+)(?:[-–](\d+))?", text)
    if match:
        a, b = int(match[1]), int(match[2] or match[1])
        i,j = sorted(((x-t.first) * (1 if t.strand == "+" else -1) for x in (a,b)))
        if not 0 <= i <= j < len(t.seq):
            raise ValueError(f"区间超出 {t.gene} 的 {t.chrom} 基因范围。")
        return i, j+1
    match = re.fullmatch(r"([ACGT]*)\[([ACGT]+)\]([ACGT]*)", text)
    if not match:
        raise ValueError("请填写染色体坐标、起点-终点或用方括号标出待测区间的参考序列。")
    motif = "".join(match.groups())
    found = set()
    for pattern, left in [(motif, len(match[1])), (reverse_complement(motif), len(match[3]))]:
        start = t.seq.find(pattern)
        while start != -1:
            found.add((start+left, start+left+len(match[2])))
            start = t.seq.find(pattern, start+1)
    if not found:
        hint = ("截图完整匹配 Fielder 的 TraesFLD2A01G486100、TraesFLD2B01G494400 和 TraesFLD2D01G483600。"
                if motif == SCREENSHOT else "")
        raise ValueError(f"参考序列在 {t.gene} 的正反链上均无完整匹配。{hint}请核实基因与位点，未生成送测引物。")
    if len(found) != 1:
        raise ValueError("区间不能唯一定位，请补充两侧序列或改用染色体坐标。")
    return found.pop()


def site_context(templates, reference, coordinate):
    a,b = coordinate
    if not 0 <= a < b <= len(reference.seq):
        raise ValueError("待测区间超出模板。")
    aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-2,
                                    open_gap_score=-6, extend_gap_score=-0.5)
    aligned = []
    for t in templates:
        if len(t.seq) * len(reference.seq) > 20000000:
            raise ValueError("基因过长，无法可靠完成全长同源区间投影。")
        if t == reference:
            mapping = list(range(len(t.seq)))
        else:
            mapping = [-1] * len(reference.seq)
            for i,j in zip(*aligner.align(reference.seq,t.seq)[0].indices):
                if i >= 0:
                    mapping[int(i)] = int(j)
        if min(mapping[a],mapping[b-1]) < 0:
            raise ValueError(f"区间边界不能映射到 {t.label}，请核对参考序列。")
        aligned.append(mapping)
    return a,b,aligned


def evidence(templates, context, products, f_len, r_len):
    a,b,maps = context
    positions = []
    for (start,end), mapping in zip(products,maps):
        lo, hi = mapping[a], mapping[b-1]
        if not (start+f_len <= lo <= hi < end-r_len):
            return None
        if any(not 10 <= min(i-start,end-1-i) <= 100 for i in (lo,hi)):
            return None
        positions.append((lo,hi))
    markers = []
    for cultivar in dict.fromkeys(t.cultivar for t in templates):
        ids = [next(i for i,t in enumerate(templates) if t.cultivar == cultivar and t.sub == sub)
               for sub in "ABD"]
        unresolved = set(combinations(range(3),2))
        for col in range(max(0,a-300),min(len(maps[0]),b+300)):
            if a <= col < b:
                continue
            offsets = [maps[i][col] for i in ids]
            bases, coords = [], []
            for i,offset in zip(ids,offsets):
                start,end = products[i]
                if not start+f_len <= offset < end-r_len:
                    break
                if min(offset-start,end-1-offset) >= READABLE:
                    break
                bases.append(templates[i].seq[offset])
                coords.append(templates[i].coordinate(offset))
            if len(bases) != 3 or len(set(bases)) < 2 or set(bases) - set("ACGT"):
                continue
            distinguished = [(x,y) for x,y in combinations(range(3),2) if bases[x] != bases[y]]
            unresolved.difference_update(distinguished)
            markers.append((cultivar,*coords,*bases," / ".join("ABD"[x]+"-"+"ABD"[y] for x,y in distinguished)))
        if unresolved:
            return None
    return tuple(markers),tuple(positions)
