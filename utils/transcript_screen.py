"""Whole annotated wheat cDNA collection screen, with no genomic DNA filter."""
import ctypes as ct
from collections import Counter
from Bio.Seq import reverse_complement

from utils.qpcr_data import transcript_sources, iter_background
from utils.qpcr_design import MAX_PRODUCT
from utils.wheat_genome import _native, _match_block, _positions


def check_transcripts(templates, pairs):
    results = [[] for _ in pairs]
    targets = {t.tx:i for i,t in enumerate(templates)}
    coverage = [set() for _ in pairs]
    patterns = [s for p in pairs for s in (p.forward,p.reverse,reverse_complement(p.forward),reverse_complement(p.reverse))]
    if not patterns:
        return results, {}
    lib = _native()
    strings = (ct.c_char_p * len(patterns))(*(x.encode("ascii") for x in patterns))
    matcher = lib.make_matcher(strings,len(patterns))
    if not matcher:
        raise ValueError("无法初始化转录组检查。")
    counts = Counter()
    cultivars = tuple(dict.fromkeys(t.cultivar for t in templates))
    try:
        for source in transcript_sources(cultivars):
            table = "FLD" if "FROM fld" in source[1] else ("ncRNA" if "FROM nc" in source[1] else "CS")
            for tx,seq in iter_background([source]):
                counts[table] += 1
                n = len(seq)
                if n < 36:
                    continue
                hits = _match_block(lib,matcher,seq.encode("ascii"),n,n+1,n,0,0)
                if len(hits)<2:
                    continue
                lefts = {}
                for pos, pat, mask in hits:
                    i, side = divmod(pat,4)
                    length = len(patterns[pat])
                    end = pos+length
                    mm = _positions(mask,length,side>=2)
                    if side<2:
                        lefts.setdefault(i,[]).append((pos,end,side,mm))
                        continue
                    for start,stop,left,lmm in lefts.get(i,()):
                        if stop > pos or end-start > MAX_PRODUCT:
                            continue
                        expected = pairs[i].products[targets[tx]] if tx in targets else None
                        if left==0 and side==3 and (start,end)==expected and not lmm and not mm:
                            coverage[i].add(tx)
                            continue
                        results[i].append((table,tx,start+1,end,"FR"[left]+"FR"[side-2],lmm,mm))
    finally:
        lib.free_matcher(matcher)
    expected_counts = {}
    if "CS" in cultivars:
        expected_counts.update(CS=133744,ncRNA=12853)
    if "FLD" in cultivars:
        expected_counts["FLD"]=120708
    if counts != expected_counts:
        raise ValueError("参考转录本库不完整，未完成特异性筛查。")
    for p,seen in zip(pairs,coverage):
        expected = {t.tx for t in templates if t.sub in p.mode}
        if seen != expected:
            raise ValueError("未在完整转录本库中复现所有预期产物。")
    return results,dict(counts)
