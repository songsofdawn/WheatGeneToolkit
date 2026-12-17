"""Read a single wheat homoeolog group and stream background sequences."""
import sqlite3
from contextlib import closing
from dataclasses import dataclass
from itertools import accumulate

from utils import db_query as db
from utils.primer_resources import database_path

EXAMPLE = "TraesCS6A02G141500"
FIELDER_DB = database_path("qpcr_fielder.sqlite")
TRANSCRIPTS = database_path("qpcr_transcripts.sqlite")


@dataclass(frozen=True)
class Template:
    cultivar: str
    gene: str
    tx: str
    seq: str
    junctions: tuple
    source: str
    chrom: str = ""
    first: int = 0
    strand: str = ""
    target: tuple = ()  # Required interval, zero based and end exclusive, in template orientation.
    equivalent: tuple = ()  # Other annotated transcripts with the same complete CDS.
    window: tuple = ()  # Allowed product boundaries, in the same coordinate system.

    @property
    def sub(self):
        chrom = db.parse_chr_from_gene_id(self.gene)
        return chrom[1] if chrom != "unknown" else "region"

    @property
    def label(self):
        if self.chrom:
            return f"{self.cultivar}-{self.sub}"
        return f"{self.cultivar}-{self.sub}.{self.tx.rsplit('.', 1)[-1]}"

    def coordinate(self, i):
        return self.first + (i if self.strand == "+" else -i)


def resolve_gene(gene):
    if gene.startswith("TraesFLD"):
        target = gene.split(".")[0]
        hits = db._fetch_df("homolog_map", """
            SELECT DISTINCT cs_gene_id FROM homolog_map
            WHERE fielder_gene_id=? AND homolog_type='RBH' AND confidence='high'
            AND same_subgenome='1' AND same_chr_num='1'
        """, (target,))
        if len(hits) != 1:
            raise ValueError("该 Fielder 基因没有唯一的同亚基因组映射。")
        return hits.iloc[0].cs_gene_id
    return db.get_primary_gene_id(gene)


def _group(gene):
    primary = resolve_gene(gene)
    chrom = db.parse_chr_from_gene_id(primary)
    if not primary or chrom == "unknown":
        raise ValueError("请输入中国春 A、B 或 D 亚基因组基因号，例如 " + EXAMPLE)
    hits = db.get_homologs_many([primary])["self_all"]
    genes = [primary]
    for sub in "ABD":
        if sub == chrom[1]:
            continue
        ids = {r.self_homolog_gene_id for r in hits.itertuples()
               if r.homolog_type == "RBH" and db.parse_chr_from_gene_id(r.self_homolog_gene_id) == chrom[0] + sub}
        if len(ids) != 1:
            raise ValueError(f"{primary} 的 {sub} 同源基因缺失或不唯一，无法自动确定 ABD 组合。")
        genes.append(ids.pop())
    genes.sort(key=db.parse_chr_from_gene_id)
    homologs = db.get_homologs_many(genes)
    links = {(r.cs_gene_id, r.self_homolog_gene_id) for r in homologs["self_all"].itertuples()
             if r.homolog_type == "RBH"}
    if any((x, y) not in links for x in genes for y in genes if x != y):
        raise ValueError("A、B、D 之间的同源记录不完整，暂不自动设计。")
    fld = []
    for g in genes:
        ids = {r.fielder_gene_id for r in homologs["fielder_all"].itertuples()
               if r.cs_gene_id == g and r.homolog_type == "RBH" and r.confidence == "high"
               and db.parse_chr_from_gene_id(g) == db.parse_chr_from_gene_id(r.fielder_gene_id)}
        fld.append(ids.pop() if len(ids) == 1 else None)
    return genes, fld


def load_targets(gene, *, genomic=False, spliced=False, cultivars=("CS","FLD")):
    genes, fld = _group(gene)
    annotation = db.get_gene_annotation(resolve_gene(gene))
    desc = annotation.iloc[0].description_en if not annotation.empty else ""
    mapping = tuple(zip(genes, fld))
    if genomic:
        return genomic_targets(mapping, cultivars), mapping, desc
    seqs = db.get_gene_sequence_resources_many(genes)
    if seqs.empty:
        raise ValueError("没有可用的中国春 cDNA。")
    seqs = seqs[seqs.sequence_type == "cdna"]
    core = db.get_transcript_core_many(genes)
    if (set(seqs.primary_gene_id) != set(genes) or core.empty
            or set(core.transcript_id) != set(seqs.transcript_id)):
        raise ValueError("中国春转录本记录与 cDNA 不完整，无法确认全部覆盖。")
    records = []
    for g in genes:
        features = db.get_gene_structure(g)
        for r in seqs[seqs.primary_gene_id == g].itertuples():
            exons = features[(features.transcript_id == r.transcript_id) & (features.feature_type == "exon")]
            sizes = [int(e.end) - int(e.start) + 1 for e in sorted(
                exons.itertuples(), key=lambda e: int(e.start), reverse=not exons.empty and exons.iloc[0].strand == "-")]
            if sum(sizes) != len(r.sequence):
                raise ValueError(f"{r.transcript_id} 外显子结构与 cDNA 长度不一致。")
            records.append(Template("CS", g, r.transcript_id, r.sequence.upper(),
                                    tuple(accumulate(sizes[:-1])), r.source))
    source = TRANSCRIPTS if spliced else FIELDER_DB
    if all(fld) and source.exists() and "FLD" in cultivars:
        with closing(sqlite3.connect(source.as_uri() + "?mode=ro", uri=True)) as conn:
            for g in fld:
                table = "fld" if spliced else "cds"
                for tx, seq, sizes in conn.execute(f"SELECT tx,seq,sizes FROM {table} WHERE gene=? AND sizes IS NOT NULL ORDER BY tx", (g,)):
                    lengths = list(map(int, sizes.split(",")))
                    label = "PGSBv1 外显子拼接 cDNA" if spliced else "KOMUGI PGSBv1 CDS"
                    records.append(Template("FLD", g, tx, seq, tuple(accumulate(lengths[:-1])), label))
    return tuple(r for r in records if r.cultivar in cultivars), mapping, desc


def genomic_targets(mapping, cultivars):
    from Bio.Seq import reverse_complement
    from utils.wheat_genome import assembly, _entries, open_reference

    records = []
    for cultivar in cultivars:
        ref = assembly(cultivar)
        coords = {r[0]:r[1:] for r in _entries(ref)}
        with open_reference(ref.fasta) as handle:
            for pair in mapping:
                g = pair[int(cultivar == "FLD")]
                if not g:
                    raise ValueError("缺少唯一的 Fielder 基因映射。")
                frame = db.get_gene_core(g) if cultivar == "CS" else db.get_fielder_gene_core(g)
                if len(frame) != 1:
                    raise ValueError(f"{g} 的坐标不唯一。")
                r = frame.iloc[0]
                n, offset, width, stride = coords[r.chromosome]
                a,b = int(r.gene_start)-1, int(r.gene_end)
                if not 0 <= a < b <= n or r.strand not in ("+", "-"):
                    raise ValueError(f"{g} 坐标错误。")
                handle.seek(offset + a // width * stride + a % width)
                seq = handle.read(b-a + ((b-1)//width-a//width)*(stride-width))
                seq = seq.replace(b"\n", b"").replace(b"\r", b"").decode("ascii").upper()
                if len(seq) != b-a or ">" in seq:
                    raise ValueError("FASTA 与索引不一致。")
                if r.strand == "-":
                    seq = reverse_complement(seq)
                records.append(Template(cultivar,g,g,seq,(),ref.fasta.name,r.chromosome,
                                        a+1 if r.strand == "+" else b,r.strand))
    return tuple(records)


def transcript_sources(cultivars):
    if "CS" in cultivars:
        yield from backgrounds(("CS",))
        yield TRANSCRIPTS, "SELECT tx,seq FROM nc"
    if "FLD" in cultivars:
        yield TRANSCRIPTS, "SELECT tx,seq FROM fld"


def backgrounds(cultivars):
    if "CS" in cultivars:
        shards = db._get_table_info("gene_sequence_resource")["shards"]
        for info in shards.values():
            yield db.PROJECT_ROOT / info["path"], (
                "SELECT transcript_id, sequence FROM gene_sequence_resource WHERE sequence_type='cdna'")
    if "FLD" in cultivars:
        yield FIELDER_DB, "SELECT tx, seq FROM cds"


def iter_background(sources):
    for path, sql in sources:
        with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)) as conn:
            for tx, seq in conn.execute(sql):
                yield tx, seq.upper()
