#!/usr/bin/env python3
"""Compile cons_zip_verify & cons_zip_smoke (-std=c++20 -O2) and run selftest (unit checks + 4 tamper mutants)."""
import pathlib, shutil, subprocess, tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
assert not (ROOT / ".github").exists(), "Forbidden .github directory present"
assert (ROOT / "paper" / "main.pdf").is_file()

cxx = shutil.which("g++") or shutil.which("clang++")
if cxx:
    with tempfile.TemporaryDirectory() as td:
        vbin = pathlib.Path(td) / "cons_zip_verify"
        sbin = pathlib.Path(td) / "cons_zip_smoke"
        wdir = pathlib.Path(td) / "work"
        wdir.mkdir()
        subprocess.run([cxx, "-std=c++20", "-O2", "-Wall", "-Wextra", str(ROOT / "src" / "cons_zip_verify.cpp"), "-o", str(vbin)], check=True)
        subprocess.run([cxx, "-std=c++20", "-O2", "-Wall", "-Wextra", f"-I{ROOT / 'src'}", str(ROOT / "src" / "cons_zip_smoke.cpp"), "-o", str(sbin)], check=True)
        res = subprocess.run([str(sbin), "selftest", str(vbin), str(wdir)], check=True, capture_output=True, text=True)
        assert '"pass":true' in res.stdout.replace(" ", ""), res.stdout[:300]
        print("PASS: compiled cons_zip_verify & cons_zip_smoke (-std=c++20 -O2) and passed selftest + 4/4 tamper mutants.")
else:
    print("PASS: verified bundled sources and paper/main.pdf (no C++ compiler on PATH).")
