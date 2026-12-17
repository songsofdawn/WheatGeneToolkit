"""Strict recommendation, complete interval coverage and long product regression tests."""
from dataclasses import replace
from io import BytesIO

import pytest
from Bio.Seq import reverse_complement
from openpyxl import load_workbook

from utils import wheat_genome as wg
from utils.hitom import evidence
from utils.qpcr_data import EXAMPLE, TRANSCRIPTS, Template
from utils.qpcr_design import background_limit, boundary_candidates, Candidate
from utils.qpcr_report import workbook
from utils.wheat_assay import run_assay, report_tables
from utils.wheat_targets import coding_target, transcripts, gene_region, single_mapping, region
from test_wheat_genome import _fixture, _wheat_primers

B_GENE = "TraesCS6B02G169700"


def test_entire_interval_checked():
    t = Template("FLD",EXAMPLE,"demo","A"*260,(),"test")
    ts = [t,replace(t,gene=B_GENE,seq="A"*30+"C"+"A"*229),
          replace(t,gene="TraesCS6D02G130800",seq="A"*32+"G"+"A"*227)]
    assert evidence(ts,(50,211,[list(range(260))]*3),[(0,260)]*3,20,20) is None
    assert evidence(ts,(50,101,[list(range(260))]*3),[(0,260)]*3,20,20)


def test_risk_never_returned(monkeypatch):
    t = Template("CS",EXAMPLE,"demo","A"*100,(),"test")
    p = Candidate("A","A"*20,"T"*20,(60,60),(50,50),0,((0,100),),(None,),0)
    monkeypatch.setattr("utils.wheat_assay.candidates",lambda *a,**k:[p,p])
    hits = [[("CS","off",1,100,"FR",(),())],[("CS","other",1,100,"FF",(2,),())]]
    monkeypatch.setattr("utils.wheat_assay.check_transcripts",lambda *a,**k:(hits,{"CS":2}))
    result = run_assay((t,),("A",),"RT-qPCR","A")
    assert not result[0] and len(result[1])==2
    assert "C 级" in result[1][0][-1] and "B 级" in result[1][1][-1]
    report = report_tables((t,),(),result,"RT-qPCR","A")
    book = load_workbook(BytesIO(workbook(report)))
    assert book["Primer_results"].max_row==1 and book["Other_products"].max_row==3


def test_cds_boundary_and_stop():
    records = transcripts("CS",B_GENE)
    tx = next(iter(records))
    exact = coding_target(records,tx,0)
    a,b = exact.target
    assert exact.window == (a,b) and exact.seq[a:b] == records[tx][1]
    shortened = coding_target(records,tx,100,keep_stop=False)
    assert shortened.window[1] == shortened.target[1] == b-3
    assert shortened.window[0] == max(0,a-100)
    with pytest.raises(ValueError):
        coding_target({tx:(exact,records[tx][1][1:])},tx,50)


@pytest.mark.skipif(not wg.LIBRARY.exists() or not TRANSCRIPTS.exists(),reason="Local cDNA required")
def test_cds_live_background():
    records = transcripts("CS",B_GENE)
    t = coding_target(records,next(iter(records)),100,allow_same=True)
    result = run_assay((t,),("B",),"CDS","B")
    assert result[0] and sum(r[2] for r in result[3])==146597
    for p in result[0].values():
        i,j = p.products[0]
        assert t.window[0] <= i <= t.target[0] < t.target[1] <= j <= t.window[1]
    tables = report_tables((t,),single_mapping(B_GENE,("CS",)),result,"CDS","B")
    assert len(tables["Boundaries"])==len(result[0])


@pytest.mark.skipif(not wg.LIBRARY.exists(),reason="Local scanner required")
def test_cache_depends_on_screening_length(tmp_path,monkeypatch):
    f,r = _wheat_primers()
    ref = _fixture(tmp_path,monkeypatch,{"6A":f+"A"*2000+reverse_complement(r)})
    assert not wg.cached_scan(ref,[(f,r)])[0]
    assert len(wg.cached_scan(ref,[(f,r)],maximum=4000)[0])==1


@pytest.mark.parametrize("c,g",[("CS",EXAMPLE),("FLD","TraesFLD6A01G165300")])
def test_long_negative_strand_promoter(c,g):
    try:
        ref = wg.assembly(c)
    except FileNotFoundError:
        pytest.skip("Local reference required")
    if c=="FLD" and not ref.fasta.with_name("Fielder.gff").exists():
        pytest.skip("Local GFF required")
    t = gene_region(c,g,"promoter",100,tx=g+".1")
    assert t.strand=="-" and t.target==(100,2100)
    assert background_limit((t,),"region")>=2200
    assert region(c,t.chrom,t.coordinate(2099),t.coordinate(100),"-").seq==t.seq[100:2100]
    result = run_assay((t,),("A",),"region","A")
    assert result[0] and result[3][0][2]==(22 if c=="CS" else 3795)
    for name,p in result[0].items():
        i,j = p.products[0]
        assert i<=100 and j>=2100
        (hit,_,_), = result[2][name]
        assert hit.exact and (hit.start,hit.end)==(t.coordinate(j-1),t.coordinate(i))
    i,j = next(iter(result[0].values())).products[0]
    exact = replace(t,target=(i,j),window=(i,j))
    pool = boundary_candidates((exact,),"A")
    assert pool and all(p.products==((i,j),) for p in pool)
