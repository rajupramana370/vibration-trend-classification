#!/bin/sh
# Run main.py on the bundled public examples and compare each result
# with its expected label / onset.  Onset is checked with the
# checker's tolerance: within 4 days of the bracket of adjacent
# readings around the expected onset.
set -e
cd "$(dirname "$0")"
rm -rf output
python3 main.py examples/input output
python3 - "$@" <<'PY'
import json, pathlib, sys
inp = pathlib.Path("examples/input")
exp = pathlib.Path("examples/expected")
out = pathlib.Path("output")
ok = 0
total = 0
for f in sorted(inp.glob("*.in")):
    total += 1
    data = json.loads(f.read_text())
    ts = data["timestamps"]
    e = json.loads((exp / (f.stem + ".out")).read_text())
    g = json.loads((out / (f.stem + ".out")).read_text())
    good = g["label"] == e["label"]
    if e["onset_time"] is not None and good:
        lo, hi = ts[0], ts[-1]
        for x in ts:
            if x == e["onset_time"]:
                lo, hi = x, x
                break
            if x < e["onset_time"]:
                lo = x
            else:
                hi = x
                break
        good = lo - 4 <= g["onset_time"] <= hi + 4
    ok += good
    print(f"{f.stem}: expected {e['label']} {e['onset_time']}  got {g['label']} {g['onset_time']}  {'PASS' if good else 'FAIL'}")
print(f"{ok}/{total} examples passed")
sys.exit(0 if ok == total else 1)
PY
