"""Cross-check the compiled wheat reference scanner and risk classification."""
import hashlib
import random
from itertools import combinations

import pytest
from Bio.Seq import reverse_complement

from utils import wheat_genome as wg
from utils.qpcr_report import genome_tables

requires_library = pytest.mark.skipif(not wg.LIBRARY.exists(), reason="Run scripts/build_wheat_scan.py first")


def _fixture(tmp_path, monkeypatch, sequences, width=60):
    fasta = tmp_path / "example.fa"
    fai = tmp_path / "example.fa.fai"
    h = hashlib.sha256()
    with fasta.open("wb") as out, fai.open("w", encoding="ascii") as index:
        for name, seq in sequences.items():
            out.write(f">{name} test\n".encode())
            h.update(f"{name}\t{len(seq)}\n".encode())
            index.write(f"{name}\t{len(seq)}\t{out.tell()}\t{width}\t{width+1}\n")
            for j in range(0, len(seq), width):
                out.write(seq[j:j+width].encode() + b"\n")
    monkeypatch.setattr(wg, "LOCAL", tmp_path)
    monkeypatch.setattr(wg, "BLOCK_LINES", 2)
    monkeypatch.setitem(wg.ASSEMBLIES, "TEST", (fasta.name, h.hexdigest()))
    return wg.assembly("TEST")


def _wheat_primers():
    from utils.qpcr_data import EXAMPLE, load_targets
    record = load_targets(EXAMPLE)[0][0]
    return record.seq[300:320], record.seq[700:721]


@requires_library
def test_mismatch_search_matches_brute_force(tmp_path, monkeypatch):
    from utils.qpcr_data import EXAMPLE, load_targets
    seq = load_targets(EXAMPLE)[0][0].seq
    rng = random.Random(42)
    for length in (18, 21, 24):
        motif = seq[50:50+length]
        variants = [motif]
        for i, j in combinations(range(length), 2):
            variant = list(motif)
            for k in [i, j]:
                variant[k] = rng.choice([base for base in "ACGT" if base != variant[k]])
            variants.append("".join(variant))
        dna = "N".join(variants) + "N" + seq
        ref = _fixture(tmp_path, monkeypatch, {"6A": dna.lower()})
        hits = [h for _, group in wg._sites(ref, [motif], wg._entries(ref), None) for h in group]
        expected = []
        for i in range(len(dna)-length+1):
            piece = dna[i:i+length]
            if "N" not in piece:
                mask = sum(1 << (2*j) for j, (a,b) in enumerate(zip(motif[::-1],piece[::-1])) if a != b)
                if mask.bit_count() <= 2:
                    expected.append((i, 0, mask))
        assert hits == expected


@requires_library
def test_opposite_strands_contig_edges_and_cache(tmp_path, monkeypatch):
    f, r = _wheat_primers()
    amplicon = f + "A" * (1000 - len(f) - len(r)) + reverse_complement(r)
    seqs = {"6A": amplicon, "6B": reverse_complement(amplicon),
            "Un": f + "T"*80 + reverse_complement(f),
            "long": f + "A"*960 + reverse_complement(r),
            "split1": f, "split2": reverse_complement(r)}
    ref = _fixture(tmp_path, monkeypatch, seqs)
    hits, n, bp = wg.cached_scan(ref, [(f,r)])
    assert n == len(seqs) and bp == sum(map(len,seqs.values()))
    assert [(p.chrom, p.start, p.end, p.left + p.right) for p in hits] == [
        ("6A",1,1000,"FR"), ("6B",1,1000,"RF"), ("Un",1,120,"FF")]
    assert all(p.exact for p in hits)
    monkeypatch.setattr(wg, "scan", lambda *args: pytest.fail("Should use complete cache"))
    assert wg.cached_scan(ref, [(f,r)])[0] == hits


@requires_library
def test_incomplete_fasta_never_cached(tmp_path, monkeypatch):
    ref = _fixture(tmp_path, monkeypatch, {"6A": "A"*500})
    ref.fasta.write_bytes(ref.fasta.read_bytes()[:-100])
    with pytest.raises(ValueError):
        wg.cached_scan(ref, [_wheat_primers()])
    assert not list((tmp_path / "genome_cache").glob("*.json"))
    ref.fai.write_text("6A\t499\t9\t60\t61\n", encoding="ascii")
    with pytest.raises(ValueError):
        wg._entries(ref)


def test_risk_rules():
    loci = {("CS", "A"): ("a", "6A", 1, 2000, "-"), ("CS", "B"): ("b", "6B", 1, 2000, "+")}
    hit = wg.GenomicProduct("CS", 0, "6A", 131, 272, "R", "F", (), ())
    assert wg.classify(hit, "A", loci) == ("目标区", "a")
    assert wg.classify(wg.replace(hit, right="R"), "A", loci)[0] == "非目标"
    other = wg.replace(hit, chrom="6B", left="F", right="R")
    assert wg.classify(other, "A", loci) == ("非目标", "b")
    assert wg.classify(other, "ABD", loci) == ("目标区", "b")
    assert wg.classify(wg.replace(other, cultivar="FLD"), "ABD", loci)[0] == "非目标"
    assert wg.verdict([])[0] == 0
    assert wg.verdict([(wg.replace(hit,end=800), "目标区", "a")])[0] == 1
    assert wg.verdict([(hit, "目标区", "a")])[0] == 2
    assert wg.verdict([(wg.replace(other,left_mm=(2,)), "非目标", "b")])[0] == 3
    report = [(hit, "目标区", "a"), (other, "非目标", "b")]
    assert wg.verdict(report)[0] == 4
    tables = genome_tables({"A-01":report}, [("CS","wheat.fa",2,4000)])
    assert tables["Genome_summary"].iloc[0]["非目标完全匹配"] == 1
    assert wg._positions(1 | (1 << 8),20,False) == (1,5)
    assert wg._positions(1 | (1 << 8),20,True) == (16,20)
