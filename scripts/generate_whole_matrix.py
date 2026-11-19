#!/usr/bin/env python3
"""Generate the main case's WHOLE matrix when the generator refuses an unfiltered launch.

S33 case design 2026-11-18 section 4 item 6 (ruling D3): the 8 GiB output cap of a wide series is a cap per LAUNCH SET (the command-line filter words), and an unfiltered generation prices the whole
series, so the real controls' y_mca series (11.7 GiB) is refused unfiltered. A check that needs every child on disk generates it in launch sets instead: this module asks the generator for the whole matrix first, and for every series it refuses on the batch cap splits that series' children in halves (controls order) until each set is accepted. Any other refusal is returned as it is.
The sets' runs/ are merged into one runs/ with a matrix.json in the controls' order, as an unfiltered generation writes it.

    generate_whole(case_dir, cwd=None, env=None) -> (returncode, text, sets)     case_dir holds constant/mainCaseControls.json and scripts/create_cases.py; runs/ must not exist
Self-test: python3 -B scripts/generate_whole_matrix.py --self-test   (the splitting and the merge, on a fake generator)
"""
from __future__ import annotations   # the release runs under /usr/bin/python3 (3.9): `Path | None` in a signature needs this

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

CAP = re.compile(r"series (\w+): .*over the [\d.]+ GiB batch cap")


def _run(generator: Path, words: list, cwd, env):
    done = subprocess.run([sys.executable, "-B", str(generator)] + words, capture_output=True, text=True, cwd=cwd, env=env)
    return done.returncode, done.stdout + done.stderr


def generate_whole(case: Path, cwd=None, env=None, generator: Path | None = None):
    generator = generator or case / "scripts" / "create_cases.py"
    sets, parts, queue = [], [], [[]]                # the first set has no filter words: a case that generates unfiltered is generated exactly as before
    runs = case / "runs"
    if runs.exists():
        return 2, f"{runs} exists: generate_whole needs a case without runs/", sets
    keep = case / ".generate_whole_parts"
    order = series_of = series = None
    while queue:
        words = queue.pop(0)
        rc, text = _run(generator, words, cwd or case, env)
        sets.append((words, rc))
        if rc == 0:
            if not parts and not queue:
                return 0, "generated unfiltered, in one set", sets
            part = keep / f"part{len(parts)}"
            part.parent.mkdir(exist_ok=True)
            shutil.move(str(runs), str(part))
            parts.append(part)
            continue
        hit = CAP.search(text)
        if not hit:
            shutil.rmtree(keep, ignore_errors=True)  # the sets already generated are of no use to a refused matrix: a negative that calls again starts clean
            return rc, text, sets                    # any other refusal is the generator's own: reported as it is
        if order is None:
            controls = json.loads((case / "constant" / "mainCaseControls.json").read_text())
            order = [c["child_id"] for c in controls["children"]]
            series_of = {c["child_id"]: c["series"] for c in controls["children"]}
            series = list(dict.fromkeys(series_of[i] for i in order))
        words = words or list(series)                # no filter = every series
        name = hit.group(1)
        kids = [i for i in order if series_of[i] == name and (name in words or i in words)]
        if len(kids) < 2:
            shutil.rmtree(keep, ignore_errors=True)
            return rc, text, sets                    # a single child over the cap: nothing left to split
        rest = [w for w in words if w != name and w not in kids]
        if rest:
            queue.append(rest)
        half = (len(kids) + 1) // 2
        queue += [kids[:half], kids[half:]]
    runs.mkdir()
    rows = {}
    for part in parts:
        for child in sorted(p for p in part.iterdir() if p.is_dir()):
            shutil.move(str(child), str(runs / child.name))
        for e in json.loads((part / "matrix.json").read_text()):
            rows[e["child_id"]] = e
    (runs / "matrix.json").write_text(json.dumps([rows[i] for i in order if i in rows], indent=1) + "\n")
    shutil.rmtree(keep)
    return 0, f"generated {len(rows)} children in {len(parts)} launch sets", sets


def self_test() -> int:
    import tempfile
    fake = '''import json, sys
from pathlib import Path
case = Path(__file__).resolve().parent.parent
c = json.loads((case / "constant" / "mainCaseControls.json").read_text())
only = [a for a in sys.argv[1:] if not a.startswith("-")]
sel = [k for k in c["children"] if not only or k["series"] in only or k["child_id"] in only]
big = [k for k in sel if k["series"] == "y_big"]
if len(big) > 2:
    sys.exit("create_cases.py: series y_big: its children write 9.0 GiB together at 5 cells (%d children), over the 8.0 GiB batch cap" % len(big))
if any(k["child_id"] == "BAD" for k in sel):
    sys.exit("create_cases.py: BAD: some other refusal")
(case / "runs").mkdir()
for k in sel:
    (case / "runs" / k["child_id"]).mkdir()
(case / "runs" / "matrix.json").write_text(json.dumps([{"child_id": k["child_id"]} for k in sel]))
'''
    bad = []

    def check(cond, what):
        print(("ok   " if cond else "FAIL ") + what)
        if not cond:
            bad.append(what)
    with tempfile.TemporaryDirectory(prefix="gwm-") as tmp:
        def make(name, ids):
            case = Path(tmp) / name
            (case / "constant").mkdir(parents=True)
            (case / "scripts").mkdir()
            (case / "scripts" / "create_cases.py").write_text(fake)
            (case / "constant" / "mainCaseControls.json").write_text(json.dumps({"children": [{"child_id": i, "series": s} for i, s in ids]}))
            return case
        ids = [("A", "s1"), ("B1", "y_big"), ("B2", "y_big"), ("B3", "y_big"), ("B4", "y_big"), ("B5", "y_big"), ("C", "s2")]
        case = make("ok", ids)
        rc, text, sets = generate_whole(case)
        got = [e["child_id"] for e in json.loads((case / "runs" / "matrix.json").read_text())]
        check(rc == 0 and got == [i for i, _ in ids] and sorted(p.name for p in (case / "runs").iterdir() if p.is_dir()) == sorted(i for i, _ in ids),
              f"y_big (5 children, over the cap above 2) is split into launch sets, every child lands in runs/, matrix.json in controls order ({text}; sets {[s for s, _ in sets]})")
        check(all(len([w for w in s if w.startswith("B")]) <= 2 for s, rc_ in sets if rc_ == 0) and any(rc_ != 0 for _, rc_ in sets), "every accepted set holds at most 2 y_big children, and the refused sets are the ones split")
        check(generate_whole(case)[0] == 2, "an existing runs/ is refused, not overwritten")
        case = make("bad", ids + [("BAD", "s3")])
        rc, text, _ = generate_whole(case)
        check(rc != 0 and "some other refusal" in text, "a refusal that is not the batch cap is returned as it is, not split")
        case = make("late", [("A", "s1"), ("B1", "y_big"), ("B2", "y_big"), ("B3", "y_big"), ("BAD", "y_big")])
        rc, text, _ = generate_whole(case)
        check(rc != 0 and "some other refusal" in text and not (case / ".generate_whole_parts").exists(), "a refusal after earlier sets succeeded is returned as it is and leaves no parts directory behind")
        case = make("one", [("B1", "y_big")] + [("B2", "y_big")] * 0)
        check(generate_whole(case)[0] == 0, "a series within the cap is generated whole, in one set")
    print("generate_whole_matrix self-test:", "FAIL" if bad else "PASS")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(self_test() if "--self-test" in sys.argv else 2)
