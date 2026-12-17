"""Build the local wheat FASTA scanning helper with GCC / MinGW-w64."""
import os
from pathlib import Path
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]
src = root / "utils" / "wheat_scan.cpp"
dest = root / "build" / "qpcr" / ("wheat_scan.dll" if os.name == "nt" else "wheat_scan.so")

def build():
    dest.parent.mkdir(parents=True, exist_ok=True)
    flags = ["-static"] if os.name == "nt" else ["-fPIC"]
    with tempfile.TemporaryDirectory(dir=dest.parent) as folder:
        temp = Path(folder) / dest.name
        subprocess.run(["g++", "-O3", "-std=c++17", "-shared", *flags, str(src), "-o", str(temp)], check=True)
        temp.replace(dest)


if __name__ == "__main__":
    build()
    print(dest)
