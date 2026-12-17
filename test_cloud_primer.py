"""Offline integrity, random access and interrupted download regression tests."""
from hashlib import sha256
import gzip
import io
import json
import os
import sqlite3
from contextlib import closing
from threading import Event
from types import SimpleNamespace

import pytest

from utils import cloud_genome as cloud
from utils import primer_resources as resources


def test_bundle_restores_without_local_databases(tmp_path):
    expected = set()
    for name, spec in resources.manifest()["files"].items():
        expected.update(spec["parts"])
        result = resources.restore(name,tmp_path)
        assert result.stat().st_size == spec["size"]
        if name.endswith(".sqlite"):
            with closing(sqlite3.connect(result.as_uri()+"?mode=ro",uri=True)) as db:
                assert db.execute("PRAGMA quick_check").fetchall()==[("ok",)]
    parts = list(resources.BUNDLE.glob("*.zst"))
    assert expected == {part.name for part in parts}
    assert max(p.stat().st_size for p in parts) < 48<<20


def test_packed_reader_and_corruption(tmp_path,monkeypatch):
    monkeypatch.setattr(cloud,"BLOCK",64)
    data = b">6A header\n"+(b"ACGT"*15+b"\n")*150
    spec = dict(size=len(data),sha256=sha256(data).hexdigest())
    path = tmp_path/"test.zst"
    cloud._pack(io.BytesIO(data),path,spec,lambda *args:None)
    with cloud.open_reference(path) as handle:
        assert handle.readline()==b">6A header\n"
        assert handle.read(200)==data[11:211]
        for i in (140,0,63,64,65,9000,len(data)):
            handle.seek(i)
            assert handle.tell()==i and handle.read(95)==data[i:i+95]
    with pytest.raises(ValueError):
        cloud._pack(io.BytesIO(data[:-1]),path,spec,lambda *args:None)


def test_range_resume(tmp_path,monkeypatch):
    data=b"0123456789"
    path=tmp_path/"partial"
    path.write_bytes(data[:5])
    spec={"compressed":len(data),"url":"https://example.org/wheat.fa.gz"}
    def response(req,timeout):
        assert req.get_header("Range")=="bytes=5-9"
        obj=io.BytesIO(data[5:])
        obj.status=206
        obj.headers={"Content-Range":"bytes 5-9/10"}
        return obj
    monkeypatch.setattr(cloud,"urlopen",response)
    cloud._download(spec,path,lambda *args:None)
    assert path.read_bytes()==data


@pytest.fixture
def cache(tmp_path, monkeypatch):
    """Exercise the actual packer and companion restoration without network or local FASTA."""
    bundle = tmp_path / "bundle"
    bundle.mkdir()
    data = {"files": {}, "genomes": {}}
    downloads = []
    bodies = {}
    for key in ("CS", "FLD"):
        raw = key.encode() * 500
        bodies[key] = gzip.compress(raw)
        data["genomes"][key] = dict(name=key+".fa", size=len(raw), sha256=sha256(raw).hexdigest(),
                                    compressed=len(bodies[key]), url=key)
    for name in ("CS.fa.fai", "FLD.fa.fai", "Fielder.gff"):
        raw = name.encode()
        (bundle / name).write_bytes(cloud.zstd.compress(raw))
        data["files"][name] = dict(size=len(raw), sha256=sha256(raw).hexdigest(), parts=[name])
    (bundle / "manifest.json").write_text(json.dumps(data), encoding="utf-8")
    monkeypatch.setattr(resources, "BUNDLE", bundle)
    monkeypatch.setattr(cloud, "CACHE", tmp_path / "cache")
    monkeypatch.setattr(cloud, "BLOCK", 128)
    monkeypatch.setattr(cloud.shutil, "disk_usage", lambda _: SimpleNamespace(free=20 << 30))
    for field in ("_verified", "_jobs", "_progress", "_retry_at"):
        monkeypatch.setattr(cloud, field, {})

    def download(spec, path, progress):
        body = bodies[spec["url"]]
        offset = path.stat().st_size if path.exists() else 0
        downloads.append((spec["url"], offset))
        with path.open("ab") as f:
            f.write(body[offset:])

    monkeypatch.setattr(cloud, "_download", download)
    return downloads


def _ensure(key):
    future, _ = cloud.job(key, start=True)
    if future:
        future.result(timeout=10)
    result = cloud.verified_reference(key)
    assert result
    return result


def test_reuse_and_repair_companions(cache):
    _ensure("CS")
    packed, index = _ensure("FLD")
    cloud._verified.clear()  # Fresh process with an existing cache.
    assert cloud.verified_reference("FLD") is None
    _ensure("FLD")
    index.unlink()
    gff = packed.with_name("Fielder.gff")
    gff.write_bytes(b"bad")
    assert cloud.verified_reference("FLD") is None
    _ensure("FLD")
    assert index.read_bytes() == b"FLD.fa.fai" and gff.read_bytes() == b"Fielder.gff"
    assert cache == [("CS", 0), ("FLD", 0)]


@pytest.mark.parametrize("fault", ["missing", "truncated", "wrong_hash", "bad_frame"])
def test_only_damaged_reference_downloads_again(cache, fault):
    _ensure("FLD")
    packed, _ = _ensure("CS")
    modified = packed.stat().st_mtime_ns
    if fault == "missing":
        packed.unlink()
    elif fault == "truncated":
        packed.write_bytes(b"bad")
    elif fault == "wrong_hash":
        other = b"x" * 1000
        cloud._pack(io.BytesIO(other), packed, dict(size=1000, sha256=sha256(other).hexdigest()),
                    lambda *args: None)
    else:
        packed.write_bytes(b"bad" + packed.read_bytes()[3:])
    if packed.exists():
        os.utime(packed, ns=(modified, modified + 2_000_000_000))
    assert cloud.verified_reference("CS") is None
    assert cloud.verified_reference("FLD")
    _ensure("CS")
    with cloud.open_reference(packed) as handle:
        assert handle.read() == b"CS" * 500
    assert cache == [("FLD", 0), ("CS", 0), ("CS", 0)]


def test_bad_block_immediately_invalidates_verified_cache(cache):
    packed, _ = _ensure("CS")
    packed.write_bytes(b"bad" + packed.read_bytes()[3:])
    with pytest.raises(ValueError), cloud.open_reference(packed) as reader:
        reader.read(1)
    assert "CS" not in cloud._verified
    _ensure("CS")


def test_periodic_full_check_ignores_unchanged_fingerprint(cache, monkeypatch):
    packed, _ = _ensure("CS")
    packed.write_bytes(b"bad" + packed.read_bytes()[3:])
    signature, expires = cloud._verified["CS"]
    monkeypatch.setattr(cloud, "fingerprint", lambda p: signature[1] if p == packed else resources.fingerprint(p))
    assert cloud.verified_reference("CS")
    monkeypatch.setattr(cloud, "time", SimpleNamespace(monotonic=lambda: expires + 1))
    assert not cloud.verified_reference("CS")
    _ensure("CS")
    assert cache == [("CS", 0), ("CS", 0)]


def test_stale_partial_retried_once(cache):
    folder = cloud.packed_path(cloud.manifest()["genomes"]["CS"]).parent
    folder.mkdir(parents=True)
    (folder / "download.gz.part").write_bytes(b"stale")
    _ensure("CS")
    assert cache == [("CS", 5), ("CS", 0)]


def test_failure_isolated_and_rate_limited(cache, monkeypatch):
    download = cloud._download
    def fail(spec, path, progress):
        raise OSError("offline")
    monkeypatch.setattr(cloud, "_download", fail)
    first, _ = cloud.job("CS", start=True)
    with pytest.raises(OSError, match="offline"):
        first.result(timeout=5)
    assert cloud.verified_reference("CS") is None
    assert cloud.job("CS", start=True)[0] is first
    monkeypatch.setattr(cloud, "_download", download)
    _ensure("FLD")
    cloud._retry_at["CS"] = 0
    _ensure("CS")


def test_concurrent_visitors_share_job(cache, monkeypatch):
    release = Event()
    download = cloud._download
    def wait(*args):
        assert release.wait(5)
        download(*args)
    monkeypatch.setattr(cloud, "_download", wait)
    first, _ = cloud.job("CS", start=True)
    try:
        assert cloud.job("CS", start=True)[0] is first
        assert cloud.verified_reference("CS") is None
    finally:
        release.set()
        first.result(timeout=10)
    _ensure("CS")
    assert cache == [("CS", 0)]


def test_streamlit_status_requires_both_references(cache, monkeypatch):
    from streamlit.testing.v1 import AppTest
    from scripts.check_streamlit import STATUS
    from utils import wheat_genome

    monkeypatch.setattr(wheat_genome, "ASSEMBLIES", {
        key: (f"offline-{key}.fa", "") for key in ("CS", "FLD")
    })
    app = AppTest.from_file(str(resources.ROOT / "app.py"), default_timeout=20)
    app.query_params["tool"] = "references"
    app.run()
    assert not app.exception
    assert STATUS.fullmatch(app.text[0].value).groups() == ("BUSY", "BUSY")
    for key in ("CS", "FLD"):
        cloud._jobs[key].result(timeout=10)
    app.run()
    assert STATUS.fullmatch(app.text[0].value).groups() == ("READY", "READY")
    assert cache == [("CS", 0), ("FLD", 0)]
    cloud.verified_reference("FLD")[0].unlink()
    monkeypatch.setattr(cloud.shutil, "disk_usage", lambda _: SimpleNamespace(free=0))
    app.run()
    with pytest.raises(OSError):
        cloud._jobs["FLD"].result(timeout=10)
    app.run()
    assert STATUS.fullmatch(app.text[0].value).groups() == ("READY", "FAILED")
