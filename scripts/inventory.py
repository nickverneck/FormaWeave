# SPDX-License-Identifier: MIT OR Apache-2.0
"""Check the lockfile inventory across all target families."""
import csv
import io
import json
from pathlib import Path
import subprocess
import sys

data = json.loads(subprocess.check_output(
    ["cargo","metadata","--all-features","--locked","--format-version","1"]))
buf = io.StringIO()
writer = csv.writer(buf,lineterminator="\n")
writer.writerow(["crate","version","declared license","crate source"])
for p in sorted(data["packages"],key=lambda p:(p["name"],p["version"])):
    if p["source"]:
        assert p["license"] and p["source"].startswith("registry+")
        writer.writerow([p["name"],p["version"],p["license"],
                         "https://crates.io/crates/{name}/{version}".format(**p)])
path = Path("docs/dependencies.csv")
if "--check" in sys.argv:
    if path.read_text()!=buf.getvalue():
        raise SystemExit("Update docs/dependencies.csv and review third-party notices")
else:
    path.write_text(buf.getvalue())
