"""Reference-backed integration tests for the wheat RT-qPCR page."""
from io import BytesIO
from unittest.mock import patch

import pytest
from Bio.Seq import reverse_complement
from openpyxl import load_workbook

from utils.qpcr_data import EXAMPLE, FIELDER_DB, load_targets
from utils.qpcr_design import _paired, _starts, candidates, screen
from utils.qpcr_report import alignment, make_tables, workbook


def test_group():
    records, mapping, _ = load_targets(EXAMPLE + ".1")
    assert mapping == (
        (EXAMPLE, "TraesFLD6A01G165300"),
        ("TraesCS6B02G169700", "TraesFLD6B01G217000"),
        ("TraesCS6D02G130800", "TraesFLD6D01G181100"),
    )
    assert [len(t.seq) for t in records if t.cultivar == "CS"] == [1554, 1614, 1624, 1635]
    if FIELDER_DB.exists():
        assert [len(t.seq) for t in records if t.cultivar == "FLD"] == [1242, 1311, 1311]
    assert load_targets("TraesCS6B02G169700")[1] == mapping
    with pytest.raises(ValueError):
        load_targets("invalid")


def test_missing_optional_db(tmp_path):
    with patch("utils.qpcr_data.FIELDER_DB", tmp_path / "missing.db"):
        records, _, _ = load_targets(EXAMPLE)
        assert len(records) == 4 and all(t.cultivar == "CS" for t in records)


def test_pair_boundaries():
    assert _paired("ACGT" + "A" * 492 + "GTCA", "ACGT", "GTCA")
    assert not _paired("ACGT" + "A" * 493 + "GTCA", "ACGT", "GTCA")
    assert not _paired("GTCAACGT", "ACGT", "GTCA")
    assert (2, (0, 6)) in list(_starts("AATGCAAGA", "AGCAAGC", 2))


@pytest.mark.parametrize("scope", [("CS",), ("FLD",), ("CS", "FLD")])
def test_reference_report(scope):
    if "FLD" in scope and not FIELDER_DB.exists():
        pytest.skip("Build the optional Fielder CDS database for this test")
    records, mapping, _ = load_targets(EXAMPLE)
    templates = tuple(t for t in records if t.cultivar in scope)
    pool = candidates(templates, ("ABD", "A"))
    passed, count, hits = screen(templates, pool)
    assert count == sum({"CS": 133744, "FLD": 120708}[c] for c in scope)
    assert {p.mode for p in passed} == {"A", "ABD"}
    if "CS" in scope:
        assert "TraesCS1B02G004200.2" in hits.values()
    for p in passed:
        for t, pos in zip(templates, p.products):
            if p.mode == "A" and t.sub != "A":
                assert pos is None
                assert not _paired(t.seq, p.forward, reverse_complement(p.reverse))
                assert not _paired(t.seq, p.reverse, reverse_complement(p.forward))
            else:
                start, end = pos
                assert t.seq[start:end].startswith(p.forward)
                assert t.seq[start:end].endswith(reverse_complement(p.reverse))
                assert 80 <= end - start <= 160
    display = alignment(templates)
    assert len(set(map(len, display))) == 1
    assert [r.replace("-", "") for r in display] == [t.seq for t in templates]
    pairs = {f"{p.mode}-{i}": p for i, p in enumerate(passed)}
    tables = make_tables(templates, mapping, pairs, count, [])
    book = load_workbook(BytesIO(workbook(tables)))
    assert book.sheetnames == list(tables)
    assert book["Products"].max_row == len(templates) * len(pairs) + 1
    assert book["Primer_results"]["B2"].value == passed[0].forward
