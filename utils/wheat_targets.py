"""Resolve single wheat loci independently of whether a full ABD triad exists."""
import sqlite3
from contextlib import closing
from dataclasses import replace
from functools import lru_cache

from Bio.Seq import reverse_complement

from utils import db_query as db
from utils.qpcr_data import FIELDER_DB, TRANSCRIPTS, Template, resolve_gene, _group
from utils.wheat_genome import assembly, _entries, open_reference

MAX_REGION = 30000  # Leave room for flanks within the Excel cell limit.


def single_mapping(gene, cultivars):
    fld = gene.split(".")[0] if gene.startswith("TraesFLD") else None
    cs = resolve_gene(gene) if not fld or "CS" in cultivars else None
    if "CS" in cultivars and not cs:
        raise ValueError("找不到中国春基因。")
    if "FLD" in cultivars and not fld:
        frame = db.get_fielder_all_hits(cs)
        ids = {r.fielder_gene_id for r in frame.itertuples()
               if r.homolog_type == "RBH" and r.confidence == "high"
               and db.parse_chr_from_gene_id(r.fielder_gene_id) == db.parse_chr_from_gene_id(cs)}
        if len(ids) != 1:
            raise ValueError("无法确定唯一的 Fielder 对应基因，请直接输入 Fielder 基因号。")
        fld = ids.pop()
    return ((cs, fld),)


def expression_targets(gene, cultivars, single=False):
    mapping = single_mapping(gene,cultivars) if single else tuple(zip(*_group(gene)))
    result = []
    for c in cultivars:
        for row in mapping:
            g = row[int(c=="FLD")]
            if not g:
                raise ValueError("无法确定唯一的同源基因，请检查所选品种。")
            records = transcripts(c,g,coding=False)
            result.append(next(iter(records.values()))[0])
    return tuple(result),mapping


def transcripts(cultivar, gene, coding=True):
    """Pairs of annotated cDNA and CDS, keyed by transcript, never by gene order."""
    if cultivar == "CS":
        data = db.get_gene_sequence_resources_many([gene])
        cdna = {r.transcript_id: r.sequence.upper() for r in data.itertuples() if r.sequence_type == "cdna"}
        cds = {r.transcript_id: r.sequence.upper() for r in data.itertuples() if r.sequence_type == "cds"}
        info = db.get_transcripts(gene)
        preferred = {r.transcript_id for r in info.itertuples() if str(r.is_canonical) == "1"}
    else:
        with closing(sqlite3.connect(TRANSCRIPTS.as_uri()+"?mode=ro", uri=True)) as conn:
            cdna = dict(conn.execute("SELECT tx,seq FROM fld WHERE gene=?", (gene,)))
        cds, preferred = {}, set()
        if coding:
            if not FIELDER_DB.exists():
                raise FileNotFoundError("缺少 Fielder CDS 库，请运行 scripts/build_qpcr_fielder.py。")
            with closing(sqlite3.connect(FIELDER_DB.as_uri()+"?mode=ro", uri=True)) as conn:
                cds = dict(conn.execute("SELECT tx,seq FROM cds WHERE gene=? AND sizes IS NOT NULL", (gene,)))
    txs = sorted(cdna, key=lambda tx: (tx not in preferred, not tx.endswith(".1"), tx))
    if not txs:
        raise ValueError(f"{gene} 没有注释 cDNA。")
    return {tx: (Template(cultivar, gene, tx, cdna[tx], (), "IWGSC cDNA" if cultivar == "CS"
                          else "PGSBv1 外显子拼接 cDNA"), cds.get(tx, "")) for tx in txs}


def coding_target(records, tx, flank, keep_stop=True, allow_same=False):
    t, cds = records[tx]
    start = t.seq.find(cds)
    if (not cds.startswith("ATG") or cds[-3:] not in ("TAA", "TAG", "TGA")
            or len(cds) % 3 or start < 0 or start != t.seq.rfind(cds)
            or any(cds[i:i+3] in ("TAA", "TAG", "TGA") for i in range(3,len(cds)-3,3))):
        raise ValueError(f"{tx} 的 CDS 不完整或在 cDNA 中定位不唯一。")
    stop = start + len(cds) - (0 if keep_stop else 3)
    if stop-start > MAX_REGION:
        raise ValueError("目标 CDS 超出支持长度。")
    same = tuple(k for k, (other, seq) in records.items()
                 if allow_same and k != tx and other.gene == t.gene and seq == cds)
    # Keep the complete cDNA for background coordinates, constrain only the design window.
    bounds = (max(0, start-flank), min(len(t.seq),stop+flank) if keep_stop else stop)
    return replace(t, target=(start,stop), equivalent=same, window=bounds)


def gene_row(cultivar, gene):
    data = db.get_gene_core(gene) if cultivar == "CS" else db.get_fielder_gene_core(gene)
    if len(data) != 1 or data.iloc[0].strand not in ("+", "-"):
        raise ValueError(f"{gene} 没有唯一、定向的基因组坐标。")
    return data.iloc[0]


@lru_cache(maxsize=64)
def _fielder_marks(path, version, tx):
    exons, coding = [], []
    with path.open("rb") as file:
        tag = b"Parent=" + tx.encode("ascii")
        for line in file:
            if tag not in line:
                continue
            fields = line.decode("ascii").strip().split("\t")
            if len(fields) == 9 and tag.decode("ascii") in fields[8].split(";"):
                if fields[2] in ("exon", "CDS"):
                    (exons if fields[2] == "exon" else coding).append((int(fields[3]),int(fields[4])))
    return exons, coding


def promoter_origin(cultivar, gene, tx, basis, row):
    if cultivar == "CS":
        df = db.get_gene_structure(gene)
        marks = [(int(r.start),int(r.end)) for r in df.itertuples()
                 if r.transcript_id == tx and r.feature_type == ("CDS" if basis=="ATG" else "exon")]
    else:
        path = assembly("FLD").fasta.with_name("Fielder.gff")
        exons, coding = _fielder_marks(path, path.stat().st_mtime_ns, tx)
        marks = coding if basis == "ATG" else exons
    if not marks:
        raise ValueError(f"缺少 {tx} 的 {basis} 坐标。")
    pos = min(a for a,b in marks) if row.strand == "+" else max(b for a,b in marks)
    if basis == "ATG":
        a = pos if row.strand == "+" else pos-2
        if region(cultivar, row.chromosome, a, a+2, row.strand).seq != "ATG":
            raise ValueError("注释 CDS 起点不能确认 ATG，请核对转录本。")
    return pos


def region(cultivar, chrom, start, end, strand="+", flank=0, gene=""):
    """One-based inclusive chromosome coordinates; offsets in the returned strand."""
    ref = assembly(cultivar)
    index = {name: cols for name,*cols in _entries(ref)}
    if chrom not in index:
        raise ValueError(f"参考基因组中没有 {chrom}。")
    n, offset, width, stride = index[chrom]
    if not (1 <= start <= end <= n and strand in ("+","-") and 0 <= flank <= 1000):
        raise ValueError("区间、方向或延伸长度无效，请检查染色体坐标。")
    if end-start+1 > MAX_REGION and not gene:
        raise ValueError(f"指定区间最长 {MAX_REGION:,} bp。")
    lo, hi = max(1,start-flank), min(n,end+flank)
    def byte(i):
        return offset + (i-1)//width * stride + (i-1)%width
    with open_reference(ref.fasta) as handle:
        handle.seek(byte(lo))
        seq = handle.read(byte(hi)-byte(lo)+1).replace(b"\r",b"").replace(b"\n",b"").decode("ascii").upper()
    if len(seq) != hi-lo+1 or ">" in seq:
        raise ValueError("FASTA 与索引不一致。")
    if strand == "-":
        seq = reverse_complement(seq)
    left = start-lo if strand == "+" else hi-end
    label = gene or f"{chrom}:{start}-{end}"
    return Template(cultivar,label,label,seq,(),ref.fasta.name,chrom,lo if strand=="+" else hi,
                    strand,(left,left+end-start+1))


def gene_region(cultivar, gene, kind, flank, *, tx=None, basis="ATG", length=2000, text=""):
    from utils.hitom import locate

    row = gene_row(cultivar, gene)
    a,b = int(row.gene_start),int(row.gene_end)
    if kind == "promoter":
        pos = promoter_origin(cultivar,gene,tx,basis,row)
        a,b = (pos-length,pos-1) if row.strand == "+" else (pos+1,pos+length)
    elif kind == "part":
        t = region(cultivar,row.chromosome,a,b,row.strand,gene=gene)
        i,j = locate(t,text)
        a,b = sorted((t.coordinate(i),t.coordinate(j-1)))
    elif kind != "gene":
        raise ValueError("请选择目标区间。")
    if b-a+1 > MAX_REGION:
        raise ValueError(f"指定区间最长 {MAX_REGION:,} bp，请缩小范围。")
    return region(cultivar,row.chromosome,a,b,row.strand,flank,gene)
