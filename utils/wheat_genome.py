"""Exhaustive short binding-site search on the two versioned wheat assemblies."""
import ctypes as ct
import hashlib
import json
import os
import tempfile
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, replace
from pathlib import Path

from Bio.Seq import reverse_complement

from utils.db_query import PROJECT_ROOT
from utils import db_query as db
from utils.cloud_genome import manifest, open_reference, packed_path

LOCAL = PROJECT_ROOT / "build" / "qpcr"
LIBRARY = LOCAL / ("wheat_scan.dll" if os.name == "nt" else "wheat_scan.so")
ASSEMBLIES = {
    "CS": ("Triticum_aestivum.IWGSC.dna.toplevel.fa",
           "db334d0ff9094b49acada23cb93ef9d8df69193424516cd79a28af149e3f8049"),
    "FLD": ("201216_Fielder_pseudomolecules_V1+unanchored_contigs.fasta",
            "542ddafea2a914ec79d74d89c893ee6e0ef085d6058306f3fae388908da9e6fb"),
}
MAX_GENOMIC_PRODUCT = 1000
BLOCK_LINES = 100000


@dataclass(frozen=True)
class Assembly:
    cultivar: str
    fasta: Path
    fai: Path
    signature: tuple


def reference_files(cultivar):
    filename, _ = ASSEMBLIES[cultivar]
    roots = [LOCAL, PROJECT_ROOT.parent / "重构网站", PROJECT_ROOT.parent / "网站重构"]
    if os.getenv("WHEAT_GENOME_DIR"):
        roots.insert(0, Path(os.environ["WHEAT_GENOME_DIR"]))
    root = next((d for d in roots if (d / filename).is_file() and (d / (filename + ".fai")).is_file()), None)
    if root:
        return root / filename, root / (filename + ".fai")
    cached = packed_path(manifest()["genomes"][cultivar])
    index = cached.with_name(filename+".fai")
    if cached.is_file() and index.is_file():
        return cached,index
    raise FileNotFoundError(f"缺少 {cultivar} 参考序列或索引 {filename} / .fai")


def assembly(cultivar):
    fasta, fai = reference_files(cultivar)
    if not LIBRARY.is_file():
        raise FileNotFoundError("未安装全基因组检索模块，请运行 python scripts/build_wheat_scan.py")
    signature = tuple((p.stat().st_size, p.stat().st_mtime_ns) for p in (fasta, fai, LIBRARY))
    return Assembly(cultivar, fasta, fai, signature)


def _entries(ref):
    rows = []
    digest = hashlib.sha256()
    for line in ref.fai.read_text(encoding="ascii").splitlines():
        name, n, offset, width, stride = line.split()[:5]
        n, offset, width, stride = map(int, (n, offset, width, stride))
        if n < 1 or not 24 <= width <= 1000 or stride - width not in (1, 2):
            raise ValueError(f"{ref.cultivar} FASTA 索引格式异常")
        rows.append((name, n, offset, width, stride))
        digest.update(f"{name}\t{n}\n".encode("ascii"))
    if digest.hexdigest() != ASSEMBLIES[ref.cultivar][1]:
        raise ValueError(f"{ref.cultivar} 染色体或未定位序列清单与指定版本不一致")
    return rows


class _Hit(ct.Structure):
    _fields_ = [("start", ct.c_uint32), ("pattern", ct.c_uint32), ("mask", ct.c_uint64)]


def _native():
    lib = ct.CDLL(str(LIBRARY))
    lib.make_matcher.argtypes = [ct.POINTER(ct.c_char_p), ct.c_int]
    lib.make_matcher.restype = ct.c_void_p
    lib.free_matcher.argtypes = [ct.c_void_p]
    lib.free_matcher.restype = None
    lib.scan_block.argtypes = [ct.c_void_p, ct.c_char_p, ct.c_int, ct.c_int, ct.c_int,
                               ct.c_int, ct.c_int, ct.POINTER(_Hit), ct.c_int]
    lib.scan_block.restype = ct.c_int
    return lib


def _match_block(lib, matcher, data, width, stride, length, skip, base):
    size = 256
    while size <= 262144:
        hits = (_Hit * size)()
        n = lib.scan_block(matcher, data, len(data), width, stride, length, skip, hits, size)
        if n == -2:
            raise ValueError("参考序列与 FASTA 索引不一致或包含无效字符。")
        if n >= 0:
            return [(base + h.start, h.pattern, h.mask) for h in hits[:n]]
        size *= 4
    raise ValueError("候选引物在基因组中重复过多，无法完成全量核对。")


def _blocks(handle, rows):
    for chrom, n, offset, width, stride in rows:
        header = handle.readline(8192)
        if not header.startswith(b">") or header[1:].split()[0] != chrom.encode() or handle.tell() != offset:
            raise ValueError(f"{chrom} FASTA 标题或偏移不符。")
        step = width * BLOCK_LINES
        previous = b""
        for start in range(0, n, step):
            size = min(step, n - start)
            byte_count = size + ((size - 1) // width) * (stride - width)
            data = handle.read(byte_count)
            if len(data) != byte_count:
                raise ValueError(f"{chrom} FASTA 序列不完整。")
            newline = handle.read(stride - width)
            if newline not in (b"\n", b"\r\n") and not (not newline and start + size == n):
                raise ValueError(f"{chrom} FASTA 换行与索引不一致。")
            skip = width if previous else 0
            yield chrom, size, (previous + data, width, stride, size + skip, skip, start - skip)
            previous = data[-width:] + newline
    if handle.read(1):
        raise ValueError("FASTA 包含未编入索引的额外序列。")


def _sites(ref, patterns, rows, progress):
    lib = _native()
    args = (ct.c_char_p * len(patterns))(*(s.encode("ascii") for s in patterns))
    matcher = lib.make_matcher(args, len(patterns))
    if not matcher:
        raise ValueError("候选序列长度或数量超出检索范围。")
    done = 0
    total = sum(row[1] for row in rows)
    pending = deque()
    try:
        with open_reference(ref.fasta) as handle, ThreadPoolExecutor(4) as executor:
            for chrom, size, block in _blocks(handle, rows):
                pending.append((chrom, size, executor.submit(_match_block, lib, matcher, *block)))
                if len(pending) >= 8:
                    name, n, future = pending.popleft()
                    yield name, future.result()
                    done += n
                    if progress:
                        progress(done, total)
            for name, n, future in pending:
                yield name, future.result()
                done += n
        if done != total:
            raise ValueError("未完成全部参考序列检查。")
        if progress:
            progress(done, total)
    finally:
        lib.free_matcher(matcher)


@dataclass(frozen=True)
class GenomicProduct:
    cultivar: str
    pair: int
    chrom: str
    start: int  # 1-based inclusive
    end: int
    left: str
    right: str
    left_mm: tuple  # one-based, counted from each primer's 3' end
    right_mm: tuple

    @property
    def exact(self):
        return not self.left_mm and not self.right_mm


def _positions(mask, length, reverse):
    return tuple(sorted(length - i if reverse else i + 1 for i in range(length) if mask & (1 << (2*i))))


def scan(ref, pairs, progress=None, maximum=MAX_GENOMIC_PRODUCT):
    rows = _entries(ref)
    patterns = []
    for fwd, rev in pairs:
        patterns.extend([fwd, rev, reverse_complement(fwd), reverse_complement(rev)])
    products = []
    prev = None
    # A single primer can also amplify a locus with inverted binding sites.
    # Keep the preceding window across block boundaries, never across contigs.
    for chrom, hits in _sites(ref, patterns, rows, progress):
        if chrom != prev:
            upstream = [deque() for _ in pairs]
            prev = chrom
        for start, index, mask in hits:
            pair, kind = divmod(index, 4)
            name = "FR"[kind % 2]
            length = len(patterns[index])
            end = start + length
            mm = _positions(mask, length, kind >= 2)
            lefts = upstream[pair]
            if kind < 2:
                lefts.append((start, end, name, mm))
                continue
            while lefts and end - lefts[0][0] > maximum:
                lefts.popleft()
            for pos, stop, left, diff in lefts:
                if stop <= start and end - pos <= maximum:
                    products.append(GenomicProduct(ref.cultivar, pair, chrom, pos + 1, end,
                                                   left, name, diff, mm))
                    if len(products) > 100000:
                        raise ValueError("基因组命中产物过多，未完成筛查。")
    return products, len(rows), sum(r[1] for r in rows)


def cached_scan(ref, pairs, progress=None, maximum=MAX_GENOMIC_PRODUCT):
    """Reuse only finished searches. Invalidate on changes to the reference, code or DLL."""
    rows = _entries(ref)
    expected = (len(rows), sum(r[1] for r in rows))
    folder = LOCAL / "genome_cache"
    folder.mkdir(parents=True, exist_ok=True)
    version = (str(ref.fasta), str(ref.fai), ref.signature, hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    todo, results = [], []
    for i, pair in enumerate(pairs):
        key = hashlib.sha256(json.dumps((version, maximum, pair)).encode()).hexdigest()
        path = folder / (key + ".json")
        try:
            value = json.loads(path.read_text(encoding="ascii"))
            if value["key"] != key or tuple(value["counts"]) != expected:
                raise ValueError()
            found = [GenomicProduct(**row) for row in value["hits"]]
            results.extend(replace(p, pair=i, left_mm=tuple(p.left_mm), right_mm=tuple(p.right_mm)) for p in found)
        except (OSError, KeyError, TypeError, ValueError):
            todo.append((i, key, path))
    if todo:
        hits, count, bp = scan(ref, [pairs[i] for i, _, _ in todo], progress, maximum)
        if (count, bp) != expected or assembly(ref.cultivar) != ref:
            raise ValueError("参考序列在筛查中发生变化，请重新运行。")
        for j, (i, key, path) in enumerate(todo):
            found = [replace(p, pair=i) for p in hits if p.pair == j]
            results.extend(found)
            with tempfile.NamedTemporaryFile(mode="w", encoding="ascii", dir=folder, delete=False) as temp:
                json.dump({"key": key, "counts": expected, "hits": [asdict(p) for p in found]}, temp)
            Path(temp.name).replace(path)
    return sorted(results, key=lambda p: p.pair), *expected


def target_loci(templates):
    result = {}
    for t in templates:
        key = (t.cultivar, t.sub)
        if key in result:
            continue
        data = db.get_gene_core(t.gene) if t.cultivar == "CS" else db.get_fielder_gene_core(t.gene)
        if len(data) != 1:
            raise ValueError(f"缺少 {t.gene} 的唯一基因组坐标。")
        row = data.iloc[0]
        result[key] = (t.gene, row.chromosome, int(row.gene_start), int(row.gene_end), row.strand)
    return result


def classify(product, mode, loci):
    for (cultivar, sub), (gene, chrom, start, end, strand) in loci.items():
        if product.cultivar != cultivar or product.chrom != chrom:
            continue
        if start <= product.start and product.end <= end:
            oriented = product.left + product.right == ("FR" if strand == "+" else "RF")
            if sub in mode and oriented:
                return "目标区", gene
            return "非目标", gene
    return "非目标", ""


def evaluate_genomes(templates, candidates, progress=None, maximum=MAX_GENOMIC_PRODUCT):
    loci = {(t.cultivar,t.sub): (t.gene, t.chrom, *sorted((t.first,t.coordinate(len(t.seq)-1))), t.strand)
            for t in templates}
    cultivars = tuple(dict.fromkeys(t.cultivar for t in templates))
    pairs = [(p.forward, p.reverse) for p in candidates]
    reports = [[] for _ in pairs]
    references = []
    for cultivar in cultivars:
        ref = assembly(cultivar)
        callback = (lambda done, total: progress(cultivar, done, total)) if progress else None
        hits, n, bp = cached_scan(ref, pairs, callback, maximum)
        references.append((cultivar, ref.fasta.name, n, bp))
        for hit in hits:
            label, gene = classify(hit, candidates[hit.pair].mode, loci)
            reports[hit.pair].append((hit, label, gene))
    return reports, references


def verdict(report):
    off = [p for p, label, _ in report if label == "非目标"]
    if any(p.exact for p in off):
        return 4, "排除 · 非目标完全匹配"
    if off:
        return 3, "需复核 · 非目标近似匹配"
    if any(p.end - p.start + 1 <= 160 for p, _, _ in report):
        return 2, "需复核 · 目标区短产物"
    if report:
        return 1, "仅目标区长产物"
    return 0, "范围内未检出产物"
