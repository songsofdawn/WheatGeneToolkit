"""Shared, self-healing cache for the two versioned wheat references."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import struct
from threading import Lock
import time
import zlib
from urllib.request import Request, urlopen

import zstandard as zstd

from utils.primer_resources import CACHE, fingerprint, manifest, restore

BLOCK = 4 << 20
RANGE = 32 << 20
VERIFY_INTERVAL = 24 * 60 * 60
_pool = ThreadPoolExecutor(max_workers=1)
_jobs = {}
_progress = {}
_verified = {}
_retry_at = {}
_lock = Lock()


def packed_path(spec):
    return CACHE / spec["sha256"] / (spec["name"]+".zst")


def _companions(cultivar, spec):
    yield spec["name"] + ".fai"
    if cultivar == "FLD":
        yield "Fielder.gff"


def _signature(cultivar, data):
    spec = data["genomes"][cultivar]
    dest = packed_path(spec)
    return (dest, fingerprint(dest), tuple(
        (data["files"][name]["sha256"], fingerprint(dest.parent / name))
        for name in _companions(cultivar, spec)
    ))


def verified_reference(cultivar):
    """Only expose a cloud reference while all verified files are unchanged."""
    record = _verified.get(cultivar)
    if not record or time.monotonic() >= record[1]:
        return None
    data = manifest()
    try:
        signature = _signature(cultivar, data)
    except FileNotFoundError:
        return None
    if record[0] == signature:
        dest = signature[0]
        return dest, dest.with_suffix(".fai")
    return None


def _invalidate(path):
    for cultivar, (signature, _) in list(_verified.items()):
        if signature[0] == Path(path):
            _verified.pop(cultivar, None)


def _download(spec, path, progress):
    """Retry at the last persisted byte. Never append a response for another range."""
    total = spec["compressed"]
    offset = path.stat().st_size if path.exists() else 0
    if offset > total:
        raise ValueError("参考文件长度异常。")
    with path.open("ab") as out:
        failures = 0
        while offset < total:
            end = min(offset+RANGE,total)-1
            request = Request(spec["url"],headers={"Range":f"bytes={offset}-{end}", "Accept-Encoding":"identity"})
            try:
                with urlopen(request, timeout=90) as response:
                    if response.status!=206 or response.headers.get("Content-Range")!=f"bytes {offset}-{end}/{total}":
                        raise OSError("数据源返回的范围与当前版本不一致。")
                    while offset<=end:
                        buf = response.read(min(1<<20,end-offset+1))
                        if not buf:
                            raise OSError("下载中断。")
                        out.write(buf)
                        offset += len(buf)
                        progress("下载",offset,total)
                    out.flush()
                failures = 0
            except OSError as exc:
                failures += 1
                if failures >= 4:
                    raise OSError(f"下载中断，重试可续传。{exc}") from exc
                time.sleep(2**failures)


def _pack(source, dest, spec, progress):
    """Store independently decompressible blocks, indexed in original FASTA byte coordinates."""
    digest = hashlib.sha256()
    compressor = zstd.ZstdCompressor(level=2,write_checksum=True)
    offsets = [0]
    size = 0
    with dest.open("wb") as out:
        for block in iter(lambda:source.read(BLOCK),b""):
            size += len(block)
            if size > spec["size"]:
                raise ValueError("参考基因组超出指定版本的长度。")
            digest.update(block)
            out.write(compressor.compress(block))
            offsets.append(out.tell())
            progress("校验与建立索引",size,spec["size"])
        if size!=spec["size"] or digest.hexdigest()!=spec["sha256"]:
            raise ValueError("参考基因组 SHA-256 不符，已停止加载。")
        index = json.dumps([size,offsets]).encode("ascii")
        out.write(index)
        out.write(struct.pack("<I",len(index)))


class _Blocks(io.RawIOBase):
    def __init__(self, file):
        self.file = file
        end = file.seek(0,2)
        if end < 4:
            raise ValueError("基因组缓存被截断。")
        file.seek(-4,2)
        length, = struct.unpack("<I",file.read(4))
        if not 0 < length <= min(end-4, 1 << 20):
            raise ValueError("基因组块索引损坏。")
        file.seek(-length-4,2)
        index = json.loads(file.read(length))
        if not isinstance(index, list) or len(index) != 2:
            raise ValueError("基因组块索引损坏。")
        self.size,self.offsets = index
        if (type(self.size) is not int or self.size <= 0
                or not isinstance(self.offsets, list)
                or len(self.offsets) != (self.size + BLOCK - 1) // BLOCK + 1
                or any(type(x) is not int for x in self.offsets)
                or self.offsets[0] != 0 or self.offsets[-1] != end-length-4
                or any(not 0 < b-a <= BLOCK*2 for a,b in zip(self.offsets,self.offsets[1:]))):
            raise ValueError("基因组块索引损坏。")
        self.pos = 0
        self.index = -1
        self.decoder = zstd.ZstdDecompressor()

    def close(self):
        self.file.close()
        super().close()

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self,pos,whence=0):
        target = (0,self.pos,self.size)[whence] + pos
        if target<0:
            raise ValueError("无效的参考序列位置。")
        self.pos = target
        return target

    def readinto(self, buf):
        if self.pos>=self.size:
            return 0
        index, offset = divmod(self.pos,BLOCK)
        if self.index != index:
            a,b = self.offsets[index:index+2]
            self.file.seek(a)
            try:
                frame = self.file.read(b-a)
                if zstd.frame_content_size(frame) != min(BLOCK, self.size-index*BLOCK):
                    raise ValueError("参考基因组块长度异常。")
                self.block = self.decoder.decompress(frame)
            except (ValueError, zstd.ZstdError) as exc:
                _invalidate(self.file.name)
                raise ValueError("参考基因组缓存校验失败。") from exc
            if len(self.block) != min(BLOCK,self.size-index*BLOCK):
                _invalidate(self.file.name)
                raise ValueError("参考基因组块不完整。")
            self.index = index
        n = min(len(buf),len(self.block)-offset)
        buf[:n] = memoryview(self.block)[offset:offset+n]
        self.pos += n
        return n


def open_reference(path):
    file = path.open("rb", buffering=1<<20)
    if path.suffix!=".zst":
        return file
    try:
        return io.BufferedReader(_Blocks(file), buffer_size=1<<20)
    except Exception:
        file.close()
        _invalidate(path)
        raise


def _verify_existing(dest, spec, progress):
    digest = hashlib.sha256()
    with open_reference(dest) as source:
        if source.raw.size != spec["size"]:
            raise ValueError("参考基因组缓存长度不符。")
        for block in iter(lambda: source.read(BLOCK), b""):
            digest.update(block)
            progress("核验已有缓存", source.tell(), spec["size"])
    if digest.hexdigest() != spec["sha256"]:
        raise ValueError("参考基因组缓存 SHA-256 不符。")


def _rebuild(dest, spec, progress):
    folder = dest.parent
    partial = folder/"download.gz.part"
    tmp = folder/"blocks.tmp"
    tmp.unlink(missing_ok=True)
    if partial.exists() and partial.stat().st_size > spec["compressed"]:
        partial.unlink()
    while True:
        current = partial.stat().st_size if partial.exists() else 0
        if shutil.disk_usage(folder).free < spec["compressed"]-current+(5<<30):
            raise OSError("云端可用空间不足，请释放空间或使用本地参考基因组。")
        _download(spec, partial, progress)
        try:
            with gzip.open(partial,"rb") as source:
                _pack(source,tmp,spec,progress)
            tmp.replace(dest)
            partial.unlink(missing_ok=True)
            return
        except (ValueError, EOFError, gzip.BadGzipFile, zlib.error) as exc:
            partial.unlink(missing_ok=True)
            if not current:
                raise ValueError("参考数据校验失败，需重新下载。") from exc
            # A stale partial can poison a resumed download. Retry once from byte zero.
        finally:
            tmp.unlink(missing_ok=True)


def _install(cultivar):
    data = manifest()
    spec = data["genomes"][cultivar]
    dest = packed_path(spec)
    folder = dest.parent
    folder.mkdir(parents=True,exist_ok=True)
    companions = [restore(name,folder, verify=True) for name in _companions(cultivar,spec)]
    stamps = [fingerprint(path) for path in companions]

    def progress(phase,done,total):
        _progress[cultivar] = (phase,done,total)

    if dest.is_file():
        stamp = fingerprint(dest)
        try:
            _verify_existing(dest, spec, progress)
        except (ValueError, struct.error, RecursionError):
            dest.unlink()
        else:
            if fingerprint(dest) != stamp:
                raise OSError("核验期间参考文件发生变化。")
    if not dest.is_file():
        _rebuild(dest, spec, progress)
    signature = _signature(cultivar, data)
    if stamps != [stamp for _, stamp in signature[2]]:
        raise OSError("核验期间参考索引或注释发生变化。")
    _verified[cultivar] = (signature, time.monotonic() + VERIFY_INTERVAL)


def _run(cultivar):
    try:
        _install(cultivar)
    except Exception:
        _retry_at[cultivar] = time.monotonic() + 600
        raise


def job(cultivar,start=False):
    """One shared job per cultivar. Changing pages does not abort another user's download."""
    with _lock:
        future = _jobs.get(cultivar)
        if (start and (future is None or future.done())
                and time.monotonic() >= _retry_at.get(cultivar, 0)
                and not verified_reference(cultivar)):
            _progress[cultivar] = ("等待准备",0,1)
            future = _jobs[cultivar] = _pool.submit(_run,cultivar)
        return future, _progress.get(cultivar)
