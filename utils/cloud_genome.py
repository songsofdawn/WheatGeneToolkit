"""On-demand public wheat assemblies. Only complete, hash-verified references are published."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import json
import shutil
import struct
from threading import Lock
import time
from urllib.request import Request, urlopen

import zstandard as zstd

from utils.primer_resources import CACHE, manifest, restore

BLOCK = 4 << 20
RANGE = 32 << 20
_pool = ThreadPoolExecutor(max_workers=1)
_jobs = {}
_progress = {}
_lock = Lock()


def packed_path(spec):
    return CACHE / spec["sha256"] / (spec["name"]+".zst")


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
        file.seek(-4,2)
        length, = struct.unpack("<I",file.read(4))
        if length > 1 << 20:
            raise ValueError("基因组块索引损坏。")
        file.seek(-length-4,2)
        self.size,self.offsets = json.loads(file.read(length))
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
                self.block = self.decoder.decompress(self.file.read(b-a))
            except zstd.ZstdError as exc:
                raise ValueError("参考基因组缓存校验失败。") from exc
            if len(self.block) != min(BLOCK,self.size-index*BLOCK):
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
        raise


def _install(cultivar):
    spec = manifest()["genomes"][cultivar]
    dest = packed_path(spec)
    folder = dest.parent
    folder.mkdir(parents=True,exist_ok=True)
    restore(spec["name"]+".fai",folder)
    if cultivar=="FLD":
        restore("Fielder.gff",folder)
    if dest.exists():
        return
    partial = folder/"download.gz.part"
    tmp = folder/"blocks.tmp"
    current = partial.stat().st_size if partial.exists() else 0
    if shutil.disk_usage(folder).free < spec["compressed"]-current+(5<<30):
        raise OSError("云端可用空间不足，请释放空间或使用本地参考基因组。")

    def progress(phase,done,total):
        _progress[cultivar] = (phase,done,total)

    _download(spec,partial,progress)
    try:
        with gzip.open(partial,"rb") as source:
            _pack(source,tmp,spec,progress)
        tmp.replace(dest)
    except (ValueError, EOFError, gzip.BadGzipFile) as exc:
        raise ValueError("参考数据校验失败，需重新下载。") from exc
    finally:
        tmp.unlink(missing_ok=True)
        partial.unlink(missing_ok=True)


def job(cultivar,start=False):
    """One shared job per cultivar. Changing pages does not abort another user's download."""
    with _lock:
        future = _jobs.get(cultivar)
        if start and (future is None or future.done()):
            _progress[cultivar] = ("等待准备",0,1)
            future = _jobs[cultivar] = _pool.submit(_install,cultivar)
        return future, _progress.get(cultivar)
