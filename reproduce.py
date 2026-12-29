"""Offline release checks. Requires only Python 3.10+ and the files beside this one."""
from pathlib import Path
import csv
import hashlib
import math
import subprocess
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent


def check(ok, message):
    if not ok:
        raise ValueError(message)


def run(name, *args):
    return subprocess.check_output(
        [sys.executable, "-B", name, *args], cwd=ROOT, encoding="utf-8"
    )


def hashes():
    # Git clients may check out a text file with CRLF. Report that case explicitly.
    count = 0
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        check(name == Path(name).name and name not in seen, "unexpected path")
        seen.add(name)
        data = (ROOT / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            check(not name.endswith(".pdf") and
                  hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest() == expected,
                  "different file: " + name)
            print("CRLF checkout, matches after LF conversion:", name)
        count += 1
    print("Manifest entries checked:", count)


def main():
    hashes()
    for name in ("verify.py", "audit_certificate.py", "compare.py"):
        result = run(name)
        check("PASS" in result, name)
        print(result.rstrip())
    for option, name in (("--rates", "rates.csv"), ("--csv", "moments.csv")):
        check(run("verify.py", option) == (ROOT / name).read_text(encoding="utf-8"), name)
    expected = (ROOT / "curves.csv").read_text(encoding="utf-8")
    actual = run("compare.py", "--csv")
    rows = list(csv.reader(actual.splitlines()))
    saved = list(csv.reader(expected.splitlines()))
    check(rows[0] == saved[0] and len(rows) == len(saved) == 402, "grid shape")
    for n, (row, ref) in enumerate(zip(rows[1:], saved[1:], strict=True)):
        check(len(row) == len(ref) == 6 and float(row[0]) == n / 100, "grid lag")
        check(all(math.isclose(float(x), float(y), abs_tol=2e-13, rel_tol=0)
                  for x, y in zip(row, ref, strict=True)), "grid at " + row[0])
    svg = ET.fromstring(run("compare.py", "--svg"))
    ref = ET.parse(ROOT / "network.svg").getroot()
    check(ET.tostring(svg) == ET.tostring(ref), "figure differs")
    print("PASS. Both rational tables, 401 comparison rows and the SVG agree.")


if __name__ == "__main__":
    main()
