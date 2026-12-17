"""Build the optional local Fielder CDS database from NBRP KOMUGI release archives."""
import io
import sqlite3
from collections import defaultdict
from contextlib import closing
from pathlib import Path
from zipfile import ZipFile

from Bio.SeqIO.FastaIO import SimpleFastaParser

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "build" / "qpcr"
OUTPUT = ROOT / "data" / "db" / "qpcr_fielder.sqlite"


def build():
    blocks = defaultdict(list)
    with ZipFile(SOURCE / "fielder.release.zip") as z, z.open("fielder.release.gff") as gff:
        for line in gff:
            if b"\tCDS\t" not in line:
                continue
            chrom, source, _, start, end, _, strand, _, attrs = line.decode().strip().split("\t")
            if source != "PGSBv1":
                raise ValueError(source)
            tx = attrs.split("Parent=")[1].split(";")[0]
            blocks[tx].append((int(start), int(end), strand, chrom))

    temp = OUTPUT.with_suffix(".sqlite.tmp")
    with closing(sqlite3.connect(temp)) as conn, conn:
        conn.execute("DROP TABLE IF EXISTS cds")
        conn.execute("CREATE TABLE cds (gene TEXT, tx TEXT PRIMARY KEY, seq TEXT, sizes TEXT)")
        with ZipFile(SOURCE / "fielder.release.cds.zip") as z, z.open("fielder.release.cds.fa") as fa:
            for title, seq in SimpleFastaParser(io.TextIOWrapper(fa, encoding="ascii")):
                tx = title.split()[0]
                gene = tx.split(".")[0]
                parts = blocks.pop(tx, None)
                if not parts:  # e.g. pseudogenes: retain only for the background screen
                    conn.execute("INSERT INTO cds VALUES (?,?,?,NULL)", (gene, tx, seq.upper()))
                    continue
                parts.sort(reverse=parts[0][2] == "-")
                sizes = [b - a + 1 for a, b, _, _ in parts]
                if not gene.startswith("TraesFLD") or sum(sizes) != len(seq):
                    raise ValueError((tx, sizes, len(seq)))
                conn.execute("INSERT INTO cds VALUES (?,?,?,?)",
                             (gene, tx, seq.upper(), ",".join(map(str, sizes))))
        if blocks:
            raise ValueError(f"Missing sequences: {len(blocks)}")
        conn.execute("CREATE INDEX gene_idx ON cds(gene)")
        print(conn.execute("SELECT COUNT(*), COUNT(DISTINCT gene) FROM cds").fetchone())
    temp.replace(OUTPUT)


if __name__ == "__main__":
    build()
