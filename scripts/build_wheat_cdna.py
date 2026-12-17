"""Build the Fielder annotated transcript library, including non-CDS exonic bases."""
import gzip
import os
import sqlite3
from collections import defaultdict
from contextlib import closing
from pathlib import Path

from Bio.Seq import reverse_complement
from Bio.SeqIO.FastaIO import SimpleFastaParser

ROOT = Path(__file__).resolve().parents[1]
REF = Path(os.getenv("WHEAT_GENOME_DIR", ROOT.parent / "重构网站"))
DB = ROOT / "data/db/qpcr_transcripts.sqlite"
FIELD = REF / "201216_Fielder_pseudomolecules_V1+unanchored_contigs.fasta"


def transcripts():
    index = {}
    for line in Path(str(FIELD) + ".fai").read_text().splitlines():
        chrom, n, offset, width, stride = line.split()[:5]
        index[chrom] = tuple(map(int, (n, offset, width, stride)))
    exons = defaultdict(list)
    with (REF / "Fielder.gff").open(encoding="ascii") as source:
        for line in source:
            if "\texon\t" not in line:
                continue
            chrom, version, _, a, b, _, strand, _, attrs = line.strip().split("\t")
            if version != "PGSBv1" or strand not in ("+", "-"):
                raise ValueError(line)
            tx = attrs.split("Parent=")[1].split(";")[0]
            exons[tx].append((chrom, int(a)-1, int(b), strand))
    with FIELD.open("rb", buffering=2**20) as genome:
        for tx, blocks in exons.items():
            pieces = []
            for chrom, a, b, strand in sorted(blocks):
                n, offset, width, stride = index[chrom]
                if not 0 <= a < b <= n or (chrom, strand) != (blocks[0][0], blocks[0][3]):
                    raise ValueError(tx)
                first = offset + a // width * stride + a % width
                last = offset + (b-1) // width * stride + (b-1) % width
                genome.seek(first)
                seq = genome.read(last-first+1).decode("ascii").replace("\n","").replace("\r","").upper()
                if len(seq) != b-a or ">" in seq:
                    raise ValueError(tx)
                pieces.append(seq)
            if blocks[0][3] == "-":
                pieces = [reverse_complement(s) for s in reversed(pieces)]
            yield tx.split(".")[0], tx, "".join(pieces), ",".join(str(len(p)) for p in pieces)


def build():
    tmp = DB.with_suffix(".sqlite.tmp")
    with closing(sqlite3.connect(tmp)) as conn, conn:
        conn.execute("DROP TABLE IF EXISTS fld")
        conn.execute("DROP TABLE IF EXISTS nc")
        conn.execute("CREATE TABLE fld(gene TEXT, tx TEXT PRIMARY KEY, seq TEXT, sizes TEXT)")
        conn.execute("CREATE TABLE nc(tx TEXT PRIMARY KEY, seq TEXT)")
        conn.executemany("INSERT INTO fld VALUES(?,?,?,?)", transcripts())
        conn.execute("CREATE INDEX fld_gene ON fld(gene)")
        with gzip.open(REF / "Triticum_aestivum.IWGSC.ncrna.fa.gz", "rt", encoding="ascii") as handle:
            conn.executemany("INSERT INTO nc VALUES(?,?)",
                             ((name.split()[0], seq.upper()) for name, seq in SimpleFastaParser(handle)))
        counts = conn.execute("SELECT (SELECT COUNT(*) FROM fld), (SELECT COUNT(*) FROM nc)").fetchone()
        print(counts)
        if counts != (120708, 12853):
            raise ValueError("Incomplete reference")
    tmp.replace(DB)


if __name__ == "__main__":
    build()
