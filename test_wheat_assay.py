"""Assay-specific checks using the local wheat examples."""
from dataclasses import replace
from itertools import combinations
from pathlib import Path

import pytest

from utils.hitom import BRIDGES, SCREENSHOT_REGION, evidence, locate
from utils.qpcr_data import EXAMPLE, TRANSCRIPTS, load_targets, resolve_gene
from utils.qpcr_design import candidates
from utils.wheat_assay import report_tables, run_assay
from utils.wheat_genome import LIBRARY, assembly
from utils.wheat_targets import expression_targets

def _fld():
    if not LIBRARY.exists():
        pytest.skip("Local scanner required")
    try:
        assembly("FLD")
    except FileNotFoundError:
        pytest.skip("Fielder FASTA required")
    return load_targets("TraesFLD2A01G486100", genomic=True, cultivars=("FLD",))


def test_actual_interval():
    templates,_,_ = _fld()
    assert resolve_gene(templates[0].gene) == "TraesCS2A02G441300"
    expected = [(695326339,695326370),(658471338,658471369),(555126972,555127003)]
    for t,(a,b) in zip(templates,expected):
        loc = locate(t,SCREENSHOT_REGION)
        assert loc == locate(t,f"{a}-{b}")
        assert loc[1]-loc[0]==32
    other = load_targets(EXAMPLE,genomic=True,cultivars=("FLD",))[0][0]
    with pytest.raises(ValueError,match="无完整匹配"):
        locate(other,SCREENSHOT_REGION)


def test_markers_must_distinguish_all_three():
    templates,_,_ = _fld()
    seq="C"*160
    ts = [replace(t,seq=seq) for t in templates]
    context=(65,90,[list(range(160))]*3)
    products=[(0,160)]*3
    for pos in (4,72,155):
        ts[1]=replace(ts[1],seq=seq[:pos]+"T"+seq[pos+1:])
        assert evidence(ts,context,products,20,20) is None
    ts[1]=replace(ts[1],seq=seq[:42]+"T"+seq[43:])
    assert evidence(ts,context,products,20,20) is None
    ts[2]=replace(ts[2],seq=seq[:110]+"G"+seq[111:])
    assert len(evidence(ts,context,products,20,20)[0])==2


def test_fielder_only_hybrid_background():
    ts,mapping,_ = _fld()
    site=locate(ts[0],SCREENSHOT_REGION)
    with pytest.raises(ValueError,match="仅使用 Fielder"):
        candidates(tuple(replace(t,cultivar="CS") for t in ts),("ABD",),"Hi-TOM","A",site)
    result=run_assay(ts,("ABD",),"Hi-TOM","A",site)
    # The former demo has additional products on chr6A even when the three
    # intended copies are distinguishable. Never show these as recommendations.
    assert result[1] and not result[0] and any(row[2]=="chr6A" for row in result[4])
    rejected=report_tables(ts,mapping,result,"Hi-TOM","A")
    assert rejected["Primer_results"].empty and "HiTOM" not in rejected


def test_fielder_clean_submission():
    _fld()
    ts,mapping,_=load_targets(EXAMPLE,genomic=True,cultivars=("FLD",))
    result=run_assay(ts,("ABD",),"Hi-TOM","A",(300,310))
    assert result[0] and result[3][0][2:]==(3795,14702880414)
    tables=report_tables(ts,mapping,result,"Hi-TOM","A")
    for name,p in result[0].items():
        assert all(18 <= len(s) <= 22 for s in (p.forward,p.reverse))
        for (start,end),(lo,hi) in zip(p.products,p.site_offsets):
            assert end-start<=300
            assert start+len(p.forward)<=lo<=hi<end-len(p.reverse)
            assert all(10<=min(i-start,end-1-i)<=100 for i in range(lo,hi+1))
        for i,j in combinations(range(3),2):
            assert any(m[4+i] != m[4+j] for m in p.markers)
        row = tables["HiTOM"].set_index("引物对").loc[name]
        assert row["带桥 F (5′→3′)"]==BRIDGES[0]+p.forward
        assert row["带桥 R (5′→3′)"]==BRIDGES[1]+p.reverse
        assert len(result[2][name]) == 3
        assert not any(row[0]==name for row in result[4])


@pytest.mark.skipif(not (LIBRARY.exists() and TRANSCRIPTS.exists()),reason="Local cDNA library required")
def test_expression_without_genomes(monkeypatch):
    def fail(*args):
        raise AssertionError("RT-qPCR must not scan gDNA")
    monkeypatch.setattr("utils.wheat_assay.evaluate_genomes",fail)
    ts,_=expression_targets("TraesCS6B02G169700",("CS","FLD"))
    result=run_assay(ts,("B",),"RT-qPCR","B")
    assert sum(r[2] for r in result[3])==267305
    assert not result[0] and result[4]
    ts,_=expression_targets("TraesCS6B02G169700",("CS",))
    result=run_assay(ts,("B",),"RT-qPCR","B")
    assert result[0]
    for p in result[0].values():
        assert all(bool(loc)==(t.sub=="B") for t,loc in zip(ts,p.products))
