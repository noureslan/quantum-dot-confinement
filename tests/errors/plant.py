"""Plant errors in copies of the project, one at a time, and run the tests.

    python tests/errors/plant.py tests/errors/known.csv

The project itself is never changed. Review A 8, a wrong sizing-curve coefficient,
is not in known.csv because this version has no sizing curves.
"""

import csv
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).parents[2]


def run_tests(folder):
    return subprocess.run([sys.executable, "-m", "pytest", "-q", "-x", "-p", "no:cacheprovider"],
                          cwd=folder, capture_output=True, text=True,
                          env={**os.environ, "OMP_NUM_THREADS": "1"})  # one thread each, or copies slow each other


def copy_project(parent):
    return Path(shutil.copytree(ROOT, Path(parent) / "copy",
                                ignore=shutil.ignore_patterns("__pycache__", ".git", ".pytest_cache")))


def check(error):
    with tempfile.TemporaryDirectory() as parent:
        folder = copy_project(parent)
        path = folder / error["file"]
        text = path.read_text(encoding="utf-8")
        if text.count(error["old"]) != 1:
            return error, "NOT PLANTED", f"text found {text.count(error['old'])} times"
        path.write_text(text.replace(error["old"], error["new"]), encoding="utf-8")
        result = run_tests(folder)
        first = [line for line in result.stdout.splitlines() if line.startswith(("FAILED", "ERROR"))]
        verdict = {0: "MISSED", 1: "caught"}.get(result.returncode, "BROKE THE TEST RUN")
        return error, verdict, first[0].split(" - ")[0] if first else ""


def main(path):
    with tempfile.TemporaryDirectory() as parent:
        if run_tests(copy_project(parent)).returncode:
            sys.exit("The tests fail before any error is planted.")
    with open(path, encoding="utf-8", newline="") as file:
        planted = list(csv.DictReader(file))
    with ThreadPoolExecutor(3) as pool:
        results = list(pool.map(check, planted))
    for error, verdict, first in results:
        print(f"{error['id']:>3} {verdict:12s} {error['what']}\n    {first}")
    caught = sum(verdict == "caught" for _, verdict, _ in results)
    print(f"\n{caught} of {len(results)} caught")
    return caught


if __name__ == "__main__":
    main(sys.argv[1])
