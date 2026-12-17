"""Build the local wheat FASTA scanning helper with GCC / MinGW-w64."""
import os
from pathlib import Path
import subprocess

root = Path(__file__).resolve().parents[1]
src = root / "utils" / "wheat_scan.cpp"
dest = root / "build" / "qpcr" / ("wheat_scan.dll" if os.name == "nt" else "wheat_scan.so")

if __name__ == "__main__":
    dest.parent.mkdir(parents=True, exist_ok=True)
    flags = ["-static"] if os.name == "nt" else ["-fPIC"]
    subprocess.run(["g++", "-O3", "-std=c++17", "-shared", *flags, str(src), "-o", str(dest)], check=True)
    print(dest)
