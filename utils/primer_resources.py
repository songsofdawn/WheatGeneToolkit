"""Restore versioned wheat databases and compile the platform-specific scanner once."""
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
from threading import Lock

import zstandard as zstd

ROOT = Path(__file__).resolve().parents[1]
BUNDLE = ROOT / "data" / "primer"
CACHE = ROOT / "build" / "qpcr" / "resources"
_LOCK = Lock()
_verified = set()


def manifest():
    return json.loads((BUNDLE / "manifest.json").read_text(encoding="utf-8"))


def database_path(name):
    local = ROOT / "data" / "db" / name
    return local if local.exists() else CACHE / name


def fingerprint(path):
    stat = path.stat()
    return stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def restore(name, folder=None, *, verify=False):
    spec = manifest()["files"][name]
    dest = (folder or CACHE) / name
    with _LOCK:
        if dest.is_file():
            key = (dest, fingerprint(dest), spec["sha256"])
            if key in _verified and not verify:
                return dest
            if verify and dest.stat().st_size == spec["size"]:
                digest = hashlib.sha256()
                with dest.open("rb") as current:
                    for block in iter(lambda: current.read(1 << 20), b""):
                        digest.update(block)
                if digest.hexdigest() == spec["sha256"]:
                    _verified.add(key)
                    return dest
        dest.parent.mkdir(exist_ok=True, parents=True)
        digest = hashlib.sha256()
        with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as out:
            tmp = Path(out.name)
        try:
            with tmp.open("wb") as out:
                for part in spec["parts"]:
                    with (BUNDLE / part).open("rb") as raw, zstd.ZstdDecompressor().stream_reader(raw) as reader:
                        for block in iter(lambda: reader.read(1 << 20),b""):
                            out.write(block)
                            digest.update(block)
            if tmp.stat().st_size != spec["size"] or digest.hexdigest() != spec["sha256"]:
                raise ValueError(f"{name} 分片校验失败，无法使用。")
            tmp.replace(dest)
            _verified.add((dest, fingerprint(dest), spec["sha256"]))
            return dest
        except zstd.ZstdError as exc:
            raise ValueError(f"{name} 压缩数据损坏。") from exc
        finally:
            tmp.unlink(missing_ok=True)


def prepare(assay, cultivars):
    from utils.wheat_genome import LIBRARY
    from utils.qpcr_data import TRANSCRIPTS, FIELDER_DB
    from scripts.build_wheat_scan import build

    with _LOCK:
        if not LIBRARY.is_file():
            try:
                build()
            except (OSError, subprocess.CalledProcessError) as exc:
                raise ValueError("无法编译筛查模块，请检查 packages.txt 中的 g++。") from exc
    if assay in ("CDS","RT-qPCR","promoter") and TRANSCRIPTS.parent == CACHE:
        restore(TRANSCRIPTS.name)
    if assay=="CDS" and "FLD" in cultivars and FIELDER_DB.parent == CACHE:
        restore(FIELDER_DB.name)
