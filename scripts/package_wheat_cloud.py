"""Create the public primer data bundle from verified local reference files."""
import hashlib
import json
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

import zstandard as zstd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from utils.wheat_genome import assembly, _entries
from utils.qpcr_data import FIELDER_DB, TRANSCRIPTS

BUNDLE = ROOT / "data" / "primer"
SOURCES = {
    "CS": ("https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-62/fasta/triticum_aestivum/dna/"
           "Triticum_aestivum.IWGSC.dna.toplevel.fa.gz", 4294990673),
    "FLD": ("https://shigen.nig.ac.jp/wheat/komugi/genome/download/"
            "201216_Fielder_pseudomolecules_V1%2Bunanchored_contigs.fasta.gz", 4373290372),
}


def fingerprint(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(4 << 20), b""):
            digest.update(block)
    return {"size": path.stat().st_size, "sha256": digest.hexdigest()}


def pack(path):
    spec = fingerprint(path)
    spec["parts"] = []
    compressor = zstd.ZstdCompressor(level=12, write_checksum=True)
    with path.open("rb") as source:
        for i, block in enumerate(iter(lambda: source.read(96 << 20), b"")):
            packed = compressor.compress(block)
            if len(packed) > 48 << 20:
                raise ValueError("Archive part too large")
            name = f"{path.name}.{i:02}.zst"
            (BUNDLE / name).write_bytes(packed)
            spec["parts"].append(name)
            print(name, len(packed), flush=True)
    return spec


def build():
    BUNDLE.mkdir(parents=True, exist_ok=True)
    for path,tables in [(FIELDER_DB,{"cds":120708}), (TRANSCRIPTS,{"fld":120708,"nc":12853})]:
        with closing(sqlite3.connect(path.as_uri()+"?mode=ro", uri=True)) as db:
            if db.execute("PRAGMA quick_check").fetchall()!=[("ok",)]:
                raise ValueError(path.name)
            for table,count in tables.items():
                if db.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]!=count:
                    raise ValueError(table)
    data = {"files":{}, "genomes":{}}
    for path in (TRANSCRIPTS, FIELDER_DB, assembly("FLD").fasta.with_name("Fielder.gff")):
        data["files"][path.name] = pack(path)
    for cultivar,(url,compressed) in SOURCES.items():
        ref = assembly(cultivar)
        if ref.fasta.suffix == ".zst":
            raise ValueError("Build the manifest from the original uncompressed FASTA.")
        records = _entries(ref)
        print("Checking", cultivar, len(records), flush=True)
        data["files"][ref.fai.name] = pack(ref.fai)
        data["genomes"][cultivar] = dict(fingerprint(ref.fasta), url=url, compressed=compressed,
                                        name=ref.fasta.name, records=len(records))
    (BUNDLE/"manifest.json").write_text(json.dumps(data, indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    build()
