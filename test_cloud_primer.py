"""Offline integrity, random access and interrupted download regression tests."""
from hashlib import sha256
import io
import sqlite3
from contextlib import closing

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
