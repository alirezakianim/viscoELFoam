#!/usr/bin/env python3
"""Retire the children of the main case that are not ACTIVE, into cases/AM2020_planar_mural_detachment/archive/retiredChildren.json; and revive them (design 2026-11-25-active-set-release.md; report 11 section 2; 12 C4, C5).

    retire_children.py plan   [--root DIR] [--hold B=REF] [--staged A,B]            what apply would move, and what is left for the CE (the notebook rows, the dry-run text): same ids the guard prints
    retire_children.py apply  [--zip PATH] [--tag T] [--on YYYY-MM-DD] [...]        splice the controls BY TEXT (the file does not round-trip through json.dumps), write the archive
    retire_children.py revive ID [ID ...] | --all [--root DIR]                       put the child, the retired children it needs, their series, pair entries and y_plug_verdict back; refuses a changed archive
    retire_children.py self-test                                                      apply then revive on a scratch copy: byte-identical controls; one flipped archive byte: revive refuses

Provenance (C4), two separate fields per child: `last_release` (sha8, tag, zip, zip sha256, the name the next release archives it as; mandatory) and `run_release` (from the newest run
record that names the child, else the preflight REPO_STAMP.json of that run, else the string UNKNOWN). apply moves the CONTROLS and the DATA of the notebook's launch cell (report 16): the
rows of every non-pending batch in BATCHES, LAUNCHES, REFERENCE_LIBRARY_*, PROBE_RUNS, ONE_CORE_BATCHES, LAUNCH_CONCURRENCY, PROBE_LAUNCHES (RESTART_*, SEED_LAUNCHES, LAUNCH_PAIRS go when no
live entry is left) go to archive["batches"], RETIRED_BATCHES gets a reason per number, STAGED_BATCHES / HOLD_BATCHES are written. The launch_plan branches of a retired batch and the dry-run
nodes are code: `plan` lists them for the case engineer. revive restores children and controls entries, NOT the notebook rows (the guard fails until a batch or HOLD names the child; the rows are
in archive["batches"] as text). Runs under /usr/bin/python3 (3.9).
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import re
import shutil
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import active_set  # noqa: E402

ARCHIVE = Path(active_set.CASE) / "archive" / "retiredChildren.json"
ZERO = "0" * 64


# ---- the controls file as text ------------------------------------------------------------------------------------------------------------------------------------------------

def _split(body: str) -> list:
    """The entries of a JSON object/array body: the text between depth-0 commas (the controls mix indents inside one child, so lines cannot say where an entry ends)."""
    items, depth, in_str, esc, start = [], 0, False, False, 0
    for k, ch in enumerate(body):
        if in_str:
            if esc:
                esc = False
            elif ch == "\\":
                esc = True
            elif ch == '"':
                in_str = False
        elif ch == '"':
            in_str = True
        elif ch in "{[":
            depth += 1
        elif ch in "}]":
            depth -= 1
        elif ch == "," and depth == 0:
            items.append(body[start:k])
            start = k + 1
    items.append(body[start:])
    return [it[1:] if k and it.startswith("\n") else it for k, it in enumerate(items)] if body.strip() else []


class Block:
    """`open` line, a body of entry texts (the text between depth-0 commas), `close` line. Re-renders byte for byte (asserted)."""

    def __init__(self, lines: list):
        self.open, self.close = lines[0], lines[-1]
        self.items = _split("\n".join(lines[1:-1]))
        if self.lines() != lines:
            raise ValueError("the block does not re-render byte for byte")

    def lines(self) -> list:
        return [self.open, *(",\n".join(self.items).split("\n") if self.items else []), self.close]

    def text(self) -> str:
        return "\n".join(self.lines())

    def key(self, k: int) -> str:
        m = re.match(r'\s*"([^"]+)":', self.items[k])
        return m.group(1) if m else ""

    def index(self, key: str) -> int:
        for k in range(len(self.items)):
            if self.key(k) == key:
                return k
        return -1


class Controls:
    """mainCaseControls.json as text: top-level entries (indent 1), the `children` / `series` / pair-table blocks (entries at indent 2)."""

    def __init__(self, text: str):
        if not text.endswith("}\n"):
            raise ValueError("the controls file does not end with '}\\n'")
        self.text0 = text
        self.top = Block(text[:-1].split("\n"))
        if self.render() != text:
            raise ValueError("the controls do not re-render byte for byte")

    def render(self) -> str:
        return self.top.text() + "\n"

    def sub(self, key: str) -> "Block":
        k = self.top.index(key)
        return Block(self.top.items[k].split("\n")) if k >= 0 else None

    def put(self, key: str, blk: "Block") -> None:
        self.top.items[self.top.index(key)] = blk.text()


def child_of(item: str) -> dict:
    return json.loads(item)


def insert_top(doc: "Controls", key: str, text: str, order: list) -> None:
    """Put a top-level entry back after the nearest key that precedes it in the file's ORIGINAL key order (stored in the archive) and is present now."""
    for pk in reversed(order[:order.index(key)]):
        if doc.top.index(pk) >= 0:
            doc.top.items.insert(doc.top.index(pk) + 1, text)
            return
    doc.top.items.insert(0, text)


def fix_counts(doc: "Controls") -> None:
    """Each series block declares `"children": N` and the generator refuses N != the children found (create_cases.py series check, L4901): after a retire or a revive N is the number of children of that series now
    in the file. The line is the series block's own (the least-indented match); the rest of the block is untouched."""
    kids = doc.sub("children")
    have = {}
    for it in kids.items:
        have[child_of(it)["series"]] = have.get(child_of(it)["series"], 0) + 1
    ser = doc.sub("series")
    for k, it in enumerate(ser.items):
        ms = list(re.finditer(r'^( +)"children": (\d+)(,?)$', it, re.M))
        if ms:
            m = min(ms, key=lambda x: len(x.group(1)))
            if sum(len(x.group(1)) == len(m.group(1)) for x in ms) != 1:
                raise SystemExit(f"retire_children: series {ser.key(k)} has two `children` counts at one indent")
            ser.items[k] = it[:m.start(2)] + str(have.get(ser.key(k), 0)) + it[m.end(2):]
    doc.put("series", ser)


# ---- the plan -------------------------------------------------------------------------------------------------------------------------------------------------------------------

def _runs(root: Path) -> list:
    d = root / "research" / "runs"
    return sorted((p.name, p.read_text(errors="replace")) for p in d.glob("*.md")) if d.is_dir() else []


def run_release(root: Path, recs: list, cid: str) -> dict:
    pat = re.compile(r"(?<![A-Za-z0-9_])" + re.escape(cid) + r"(?![A-Za-z0-9_])")
    hit = [(n, t) for n, t in recs if pat.search(t)]
    out = {"run_records": [n for n, _ in hit][-5:], "run_release": "UNKNOWN"}
    for n, t in reversed(hit):
        m = re.search(r"Release[ :]+([0-9a-f]{8})(?:, tag (digest-[0-9a-f]{12}))?", "\n".join(t.splitlines()[:8]))
        if m:
            out["run_release"] = {"sha8": m.group(1), "tag": m.group(2), "source": "run record " + n}
            return out
        stamp = root / "preflight" / (n[:15] + "-am2020-main-case") / "artifacts" / "main_case_v1" / "REPO_STAMP.json"
        if re.match(r"\d{8}-\d{6}", n) and stamp.is_file():
            out["run_release"] = {"sha8": None, "tag": json.loads(stamp.read_text()).get("tag"), "source": "REPO_STAMP.json of " + stamp.parent.parent.parent.name}
            return out
    return out


def plan(root: Path, hold=None, staged=None, also=()) -> dict:
    r = active_set.compute(root, hold, staged, also)
    ctl = r["controls"]
    kids = {c["child_id"]: c for c in ctl["children"]}
    retire = [i for i in [c["child_id"] for c in ctl["children"]] if i not in r["why"]]
    gone = set(retire)
    drop_series = [s for s in ctl["series"] if s not in r["series"]]
    pairs = []
    for t in active_set.PAIR_TABLES:
        for k, e in enumerate(ctl.get(t, [])):
            ids = [s for s in active_set._strings(e) if s in kids]
            if ids and any(i in gone for i in ids):
                if not all(i in gone for i in ids):
                    raise SystemExit(f"retire_children: {t}[{k}] names an active child and a retiring one: {ids}; the closure should have kept both")
                pairs.append((t, k, ids))
    pv = ctl.get("y_plug_verdict")
    pv_drop = None
    if pv:
        live = [s for s in pv["series"] if s in r["series"]]
        if live and len(live) != len(pv["series"]):
            raise SystemExit("retire_children: y_plug_verdict keeps some plug series and drops others; a partial prune is not built (C5 retires the whole block when no plug child stays)")
        pv_drop = not live
    batches = {}
    for b, ids in r["rows"].items():
        for i in ids.split():
            batches.setdefault(i, []).append(b)
    return {"r": r, "retire": retire, "series": drop_series, "pairs": pairs, "y_plug_verdict": pv_drop, "batches": batches,
            "retired_rows": sorted(b for b in r["rows"] if b not in r["pending"]), "kids": kids}


def print_plan(p: dict, root: Path) -> None:
    r = p["r"]
    print(f"ACTIVE {len(r['active'])} children (BATCH {r['batch']}, STAGED {list(r['staged'])}, HOLD {sorted(r['hold'])})")
    print(f"RETIRE {len(p['retire'])} children: " + " ".join(p["retire"]))
    print(f"RETIRE {len(p['series'])} series blocks: " + " ".join(p["series"]))
    print(f"RETIRE {len(p['pairs'])} pair-table entries: " + " ".join(f"{t}[{k}]" for t, k, _ in p["pairs"]) + f"; y_plug_verdict block: {'yes' if p['y_plug_verdict'] else 'no'}")
    print(f"NOTEBOOK (apply moves them to the archive): {len(p['retired_rows'])} BATCHES rows {p['retired_rows']} and their entries in the other batch tables")
    print("LEFT FOR THE CASE ENGINEER (code, apply does not touch it): the launch_plan branches of those batches, the dry-run text the guard names (check_active_set.py)")


# ---- the notebook's launch cell: the data of retired batches ----------------------------------------------------------------------------------------------------------------------

RETIRE_DICTS = ("BATCHES", "LAUNCHES", "REFERENCE_LIBRARY_BY_BATCH", "REFERENCE_LIBRARY_BY_LAUNCH", "PROBE_RUNS")     # multi-line dict literals: an entry is removed with the comment lines above it
FLAT_TABLES = ("ONE_CORE_BATCHES", "LAUNCH_CONCURRENCY", "PROBE_LAUNCHES", "RESTART_LAUNCHES", "RESTART_OPTIONAL", "SEED_LAUNCHES", "LAUNCH_PAIRS")     # rewritten from the literal; the statement goes when no live entry is left
NARRATIVE = re.compile(r"^# BATCH (\d+)\b")


def _bn(key):
    return key[0] if isinstance(key, tuple) else key


def _chars(line: str, byte_off: int) -> int:
    return len(line.encode()[:byte_off].decode())


def _rtext(on: str, last: dict, b: int, ids: list) -> str:
    kids = "children " + " ".join(ids[:4]) + (" ..." if len(ids) > 4 else "") if ids else "no BATCHES row"
    return (f"returned and retired from the active set on {on} ({kids}; design 2026-11-25-active-set-release.md); its rows are in {ARCHIVE.as_posix()} (key batches), "
            f"the run reproduces from release {last['sha8']} (tag {last['tag']}) or the release its run record names, not from this package")


def retire_notebook_cell(src: str, pending: set, hold: dict, staged: tuple, on: str, last: dict) -> tuple:
    """-> (new cell text, {batch number: archive record}). The cell's top-level literal tables lose every batch that is not pending; RETIRED_BATCHES gains a reason per number (an old reason is kept);
    STAGED_BATCHES and HOLD_BATCHES are written. Idempotent: a second pass changes nothing."""
    tree = ast.parse(src)
    lines = src.split("\n")
    stmt = {}
    for n in tree.body:
        if isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name):
            stmt.setdefault(n.targets[0].id, n)
    rec: dict = {}
    edits: list = []            # (first line, last line, replacement lines), 1-based inclusive

    def R(b):
        return rec.setdefault(b, {"tables": {}, "comments": []})
    rows = {}
    if "BATCHES" in stmt:
        for k, v in zip(stmt["BATCHES"].value.keys, stmt["BATCHES"].value.values):
            rows[ast.literal_eval(k)] = ast.literal_eval(v)[0].split()
    for name in RETIRE_DICTS:
        st = stmt.get(name)
        if st is None:
            continue
        d = st.value
        keys = [ast.literal_eval(k) for k in d.keys]
        if all(_bn(k) in pending for k in keys):
            continue
        out = [lines[st.lineno - 1][:_chars(lines[st.lineno - 1], d.col_offset)] + "{"]
        prev_end = st.lineno
        for k, kn, v in zip(keys, d.keys, d.values):
            lead_from = prev_end + 1
            if kn.lineno < lead_from and kn.lineno != st.lineno:
                raise SystemExit(f"retire_children: {name}: two entries share line {kn.lineno}; the notebook mover reads one entry per line")
            lead = lines[lead_from - 1:kn.lineno - 1] if kn.lineno >= lead_from else []
            el = lines[kn.lineno - 1:v.end_lineno]
            endc = _chars(lines[v.end_lineno - 1], v.end_col_offset)
            m = re.search(r"#.*$", lines[v.end_lineno - 1][endc:])
            el[-1] = el[-1][:endc] + "," + ("   " + m.group(0) if m else "")
            if _chars(lines[kn.lineno - 1], kn.col_offset) > 0 and el[0][:_chars(lines[kn.lineno - 1], kn.col_offset)].strip():
                el[0] = "    " + el[0][_chars(lines[kn.lineno - 1], kn.col_offset):]
            if _bn(k) in pending:
                out += lead + el
            else:
                r = R(_bn(k))
                r["tables"][name if not isinstance(k, tuple) else name + "/" + str(k[1])] = ast.get_source_segment(src, v)
                if "".join(lead).strip():
                    r["comments"].append("\n".join(x for x in lead if x.strip()))
            prev_end = v.end_lineno
        if st.end_lineno > prev_end:
            out += [x for x in lines[prev_end:st.end_lineno - 1]]
        out.append("}")
        if len(out) == 2:
            out = [out[0][:-1] + "{}"]
        edits.append((st.lineno, st.end_lineno, out))
    for name in FLAT_TABLES:
        st = stmt.get(name)
        if st is None:
            continue
        val = ast.literal_eval(st.value)
        keep = type(val)(x for x in val if x in pending) if isinstance(val, tuple) else {k: v for k, v in val.items() if _bn(k) in pending}
        if len(keep) == len(val):
            continue
        for x in (val if isinstance(val, tuple) else val.items()):
            b = x if isinstance(val, tuple) else x[0]
            if b not in pending:
                R(b)["tables"][name] = True if isinstance(val, tuple) else repr(x[1])
        if any("#" in ln for ln in lines[st.lineno - 1:st.end_lineno]):
            raise SystemExit(f"retire_children: {name} carries a comment inside its statement; the mover rewrites the literal and would lose it")
        if keep:
            edits.append((st.lineno, st.end_lineno, [f"{name} = {keep!r}"]))
        else:               # nothing live reads it: the statement goes with the paragraph that starts `# NAME:` directly above it
            first = st.lineno
            j = st.lineno - 1
            while j >= 1 and lines[j - 1].startswith("#") and not lines[j - 1].startswith(("# >>>", "# <<<")):
                if lines[j - 1].startswith(f"# {name}"):
                    first = j
                    break
                j -= 1
            edits.append((first, st.end_lineno, []))
    # the narrative paragraphs above `BATCH = n`: `# BATCH nn ...` plus its continuation lines
    if "BATCH" in stmt:
        top = stmt["BATCH"].lineno - 1
        j = top
        while j >= 1 and lines[j - 1].startswith("#"):
            j -= 1
        para, cur = [], None
        for ln in range(j + 1, top + 1):
            m = NARRATIVE.match(lines[ln - 1])
            if m:
                cur = [int(m.group(1)), ln, ln]
                para.append(cur)
            elif cur:
                cur[2] = ln
        for b, a, z in para:
            if b not in pending:
                R(b)["comments"].append("\n".join(lines[a - 1:z]))
                edits.append((a, z, []))
    for b in sorted(set(rows) | set(rec)):
        if b not in pending:
            R(b)
    old_ret = ast.literal_eval(stmt["RETIRED_BATCHES"].value) if "RETIRED_BATCHES" in stmt else {}
    new_ret = dict(old_ret)
    for b in sorted(rec):
        new_ret.setdefault(b, _rtext(on, last, b, rows.get(b, [])))
        rec[b].update({"retired_on": on, "reason": new_ret[b], "children": rows.get(b, [])})
    if "RETIRED_BATCHES" in stmt:
        st = stmt["RETIRED_BATCHES"]
        first = st.lineno
        j = st.lineno - 1
        while j >= 1 and lines[j - 1].startswith("#"):
            if lines[j - 1].startswith("# RETIRED_BATCHES:"):
                first = j
            j -= 1
        body = ["# RETIRED_BATCHES: every batch that left the active set (scripts/retire_children.py apply), with its reason. launch_plan refuses a number found here with the word RETIRED; its rows are in",
                f"# {ARCHIVE.as_posix()} (key batches) and in no live table; scripts/check_notebook_batch_selector.py requires exactly that, and check_active_set.py clause (b) fails on a live row of a non-pending batch.",
                "RETIRED_BATCHES = {"] + [f"    {b}: {r!r}," for b, r in sorted(new_ret.items())] + ["}"]
        edits.append((first, st.end_lineno, body))
    st_new = [f"STAGED_BATCHES = {tuple(sorted(staged))!r}",
              "# HOLD_BATCHES: batch -> a line of research/FUTURE_WORK_QUEUE.md that names a child of the batch: a returned batch whose continuation is planned stays in the active set (scripts/check_active_set.py clause (b); at most MAX_HOLDS with STAGED).",
              "# A hold is not a default: BATCH selects what runs.",
              f"HOLD_BATCHES = {dict(sorted(hold.items()))!r}"]
    if "STAGED_BATCHES" in stmt:
        st = stmt["STAGED_BATCHES"]
        z = st.end_lineno
        if "HOLD_BATCHES" in stmt:        # a second pass: STAGED, its comment lines, HOLD are one block
            h = stmt["HOLD_BATCHES"]
            if h.lineno < st.lineno or any(x.strip() and not x.startswith("#") for x in lines[st.end_lineno:h.lineno - 1]):
                raise SystemExit("retire_children: HOLD_BATCHES is not directly after STAGED_BATCHES (comment lines only between); the mover does not know where it ends")
            z = h.end_lineno
        edits.append((st.lineno, z, st_new))
    else:
        raise SystemExit("retire_children: the launch cell has no STAGED_BATCHES literal")
    # apply the edits bottom-up
    edits.sort(key=lambda e: e[0], reverse=True)
    for a, z, new in edits:
        lines[a - 1:z] = new
    return "\n".join(lines), rec


def retire_notebook(root: Path, p: dict, last: dict, on: str, arc: dict):
    """Fill arc["batches"]; -> (the notebook's new text in the file's own JSON layout, or None when nothing changes; the number of batches moved)."""
    npath = root / active_set.NOTEBOOK
    raw = npath.read_text()
    nb = json.loads(raw)
    if json.dumps(nb, indent=1, ensure_ascii=True) + "\n" != raw:
        raise SystemExit("retire_children: the notebook does not re-serialise byte for byte (indent 1, ascii); nothing written")
    idx = [k for k, c in enumerate(nb["cells"]) if c["cell_type"] == "code" and "# >>> launch_plan" in "".join(c["source"])]
    if len(idx) != 1:
        raise SystemExit(f"retire_children: {len(idx)} notebook code cells carry `# >>> launch_plan`; exactly one must")
    src = "".join(nb["cells"][idx[0]]["source"])
    new, rec = retire_notebook_cell(src, set(p["r"]["pending"]), p["r"]["hold"], p["r"]["staged"], on, last)
    for b, r in rec.items():
        arc["batches"].setdefault(str(b), r)
    if new == src:
        return None, len(rec)
    nb["cells"][idx[0]]["source"] = new.splitlines(True)
    return json.dumps(nb, indent=1, ensure_ascii=True) + "\n", len(rec)



# ---- apply / revive ---------------------------------------------------------------------------------------------------------------------------------------------------------

def _sha(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def seal(arc: dict) -> str:
    arc.pop("integrity_sha256", None)       # always the LAST key: load_archive finds it at the end of the file
    arc["integrity_sha256"] = ZERO
    body = json.dumps(arc, indent=1, ensure_ascii=False) + "\n"
    arc["integrity_sha256"] = _sha(body.encode())
    return json.dumps(arc, indent=1, ensure_ascii=False) + "\n"


def load_archive(path: Path) -> dict:
    raw = path.read_bytes()
    text = raw.decode("utf-8", errors="replace")
    m = re.search(r'"integrity_sha256": "([0-9a-f]{64})"\s*\}\s*$', text)
    if not m or _sha((text[:m.start(1)] + ZERO + text[m.end(1):]).encode()) != m.group(1):
        raise SystemExit(f"retire_children: REFUSED: {path} does not match its integrity_sha256 (a byte of the archive changed); restore it from its release zip before any revive")
    return json.loads(text)


def empty_archive() -> dict:
    return {"_what": "Children retired from mainCaseControls.json (design 2026-11-25-active-set-release.md). Never read by create_cases.py. `text` fields are the verbatim controls lines; revive with scripts/retire_children.py.",
            "format": 1, "children": [], "series": {}, "pair_entries": [], "pair_tables_dropped": {}, "y_plug_verdict": None, "batches": {}, "log": [], "integrity_sha256": ZERO}


def apply(root: Path, zip_path: Path, tag: str, on: str, hold=None, staged=None, also=()) -> dict:
    p = plan(root, hold, staged, also)
    cpath = root / active_set.CONTROLS
    old = cpath.read_text()
    doc = Controls(old)
    old_parsed = json.loads(old)
    apath = root / ARCHIVE
    arc = load_archive(apath) if apath.is_file() else empty_archive()
    arc.setdefault("top_order", [doc.top.key(k) for k in range(len(doc.top.items))])
    zbytes = zip_path.read_bytes()
    last = {"sha8": _sha(zbytes)[:8], "tag": tag, "zip": f"packages/{zip_path.name}", "zip_sha256": _sha(zbytes), "archived_by_the_next_release_as": f"packages/archive_AM2020_main_case_{_sha(zbytes)[:8]}.zip"}
    recs = _runs(root)
    gone = set(p["retire"])
    kids = doc.sub("children")
    ids = [child_of(it)["child_id"] for it in kids.items]
    keep = []
    for k, (cid, it) in enumerate(zip(ids, kids.items)):
        if cid in gone:
            c = child_of(it)
            arc["children"].append({"child_id": cid, "series": c["series"], "batches": sorted(p["batches"].get(cid, [])), "seq": k, "prev": ids[k - 1] if k else None, "retired_on": on,
                                    "last_release": last, **run_release(root, recs, cid), "text": it})
        else:
            keep.append(it)
    kids.items = keep
    doc.put("children", kids)
    ser = doc.sub("series")
    for name in p["series"]:
        k = ser.index(name)
        arc["series"][name] = {"prev": ser.key(k - 1) if k else None, "text": ser.items[k]}
    ser.items = [it for k, it in enumerate(ser.items) if ser.key(k) not in set(p["series"])]
    doc.put("series", ser)
    fix_counts(doc)
    for t in active_set.PAIR_TABLES:
        tb = doc.sub(t)
        if tb is None:
            continue
        drop = {k for tt, k, _ in p["pairs"] if tt == t}
        for k in sorted(drop):
            arc["pair_entries"].append({"table": t, "index": k, "child_ids": [i for tt, kk, ii in p["pairs"] if tt == t and kk == k for i in ii], "text": tb.items[k]})
        tb.items = [it for k, it in enumerate(tb.items) if k not in drop]
        if tb.items or not drop:
            doc.put(t, tb)
        else:                               # a table with no entry left is REMOVED: the generator accepts an absent table and refuses an empty s25_rt1_pairs (create_cases.py L2401)
            arc.setdefault("pair_tables_dropped", {})[t] = {"open": tb.open, "close": tb.close}
            del doc.top.items[doc.top.index(t)]
    if p["y_plug_verdict"]:
        k = doc.top.index("y_plug_verdict")
        arc["y_plug_verdict"] = {"text": doc.top.items[k]}
        del doc.top.items[k]
    arc.setdefault("batches", {})
    nb_new, n_batches = retire_notebook(root, p, last, on, arc)
    if not gone and nb_new is None:
        print("retire_children: nothing to retire")
        return p
    new = doc.render()
    # the proof: parsed-new == parsed-old minus what was retired; no remaining value names a retired child
    exp = json.loads(old)
    exp["children"] = [c for c in exp["children"] if c["child_id"] not in gone]
    for s in p["series"]:
        del exp["series"][s]
    for name, sp in exp["series"].items():
        if isinstance(sp.get("children"), int):
            sp["children"] = sum(1 for c in exp["children"] if c["series"] == name)
    for t in active_set.PAIR_TABLES:
        exp[t] = [e for k, e in enumerate(old_parsed.get(t, [])) if not any(tt == t and kk == k for tt, kk, _ in p["pairs"])]
        if t not in old_parsed or (not exp[t] and p["pairs"]):
            exp.pop(t, None)
    if p["y_plug_verdict"]:
        del exp["y_plug_verdict"]
    if json.loads(new) != exp:
        raise SystemExit("retire_children: the spliced controls differ from the old controls minus the retired entries; nothing written")
    left = sorted({s for s in active_set._strings(json.loads(new)) if s in gone})
    if left:
        raise SystemExit(f"retire_children: a remaining value still names a retired child {left}; nothing written")
    arc["log"].append({"on": on, "retired": p["retire"], "series": p["series"], "batches": sorted(int(b) for b in arc["batches"]), "controls_sha256_before": _sha(old.encode()), "controls_sha256_after": _sha(new.encode())})
    apath.parent.mkdir(parents=True, exist_ok=True)
    apath.write_text(seal(arc))
    cpath.write_text(new)
    if nb_new is not None:
        (root / active_set.NOTEBOOK).write_text(nb_new)
    print(f"retired {len(gone)} children, {len(p['series'])} series, {len(p['pairs'])} pair entries, {n_batches} notebook batches; archive {ARCHIVE} sealed")
    return p


def revive(root: Path, want: list, everything: bool) -> list:
    apath = root / ARCHIVE
    if not apath.is_file():
        raise SystemExit(f"retire_children: no archive at {apath}")
    arc = load_archive(apath)
    rec = {c["child_id"]: c for c in arc["children"]}
    if everything:
        want = list(rec)
    unknown = [w for w in want if w not in rec]
    if unknown:
        raise SystemExit(f"retire_children: not in the archive: {unknown}")
    gen = active_set.generator_tables()
    parent = dict(gen["pairs"])
    # closure over the archived children: any value that is an archived id, the create_cases parent tables
    todo, got = list(want), set()
    while todo:
        i = todo.pop()
        if i in got:
            continue
        got.add(i)
        c = child_of(rec[i]["text"])
        need = [s for s in active_set._strings(c, skip_top_key="child_id") if s in rec]
        need += [parent[i]] if i in parent and parent[i] in rec else []
        need += [gen["xu_parent"]] if c["series"] in gen["xu_series"] and gen["xu_parent"] in rec else []
        todo += [n for n in need if n not in got]
    cpath = root / active_set.CONTROLS
    doc = Controls(cpath.read_text())
    kids = doc.sub("children")
    ids = [child_of(it)["child_id"] for it in kids.items]
    for i in sorted(got, key=lambda x: rec[x]["seq"]):
        a = rec[i]["prev"]
        while a is not None and a not in ids:
            a = rec[a]["prev"] if a in rec else None
        pos = 0 if a is None else ids.index(a) + 1
        kids.items.insert(pos, rec[i]["text"])
        ids.insert(pos, i)
    doc.put("children", kids)
    need_series = {rec[i]["series"] for i in got}
    ser = doc.sub("series")
    for name in sorted(need_series & set(arc["series"]), key=lambda s: list(arc["series"]).index(s)):
        a = arc["series"][name]["prev"]
        while a is not None and ser.index(a) < 0:
            a = arc["series"][a]["prev"] if a in arc["series"] else None
        ser.items.insert(0 if a is None else ser.index(a) + 1, arc["series"][name]["text"])
        del arc["series"][name]
    doc.put("series", ser)
    fix_counts(doc)
    present = set(ids)
    for e in sorted([e for e in arc["pair_entries"] if set(e["child_ids"]) <= present], key=lambda e: e["index"]):
        tb = doc.sub(e["table"])
        if tb is None:                      # the table was dropped with its last entry: recreate it after the key it followed
            d = arc["pair_tables_dropped"].pop(e["table"])
            tb = Block([d["open"], d["close"]])
            insert_top(doc, e["table"], tb.text(), arc["top_order"])
        tb.items.insert(min(e["index"], len(tb.items)), e["text"])
        doc.put(e["table"], tb)
        arc["pair_entries"].remove(e)
    if arc["y_plug_verdict"] and any(rec[i]["series"] in gen["plug_series"] for i in got):
        insert_top(doc, "y_plug_verdict", arc["y_plug_verdict"]["text"], arc["top_order"])
        arc["y_plug_verdict"] = None
    arc["children"] = [c for c in arc["children"] if c["child_id"] not in got]
    arc["log"].append({"on": time.strftime("%Y-%m-%d"), "revived": sorted(got)})
    json.loads(doc.render())
    cpath.write_text(doc.render())
    apath.write_text(seal(arc))
    pins = sorted(set(got) & set(arc.get("interval_legacy_pins", {}).get("pins", {})))
    print(f"revived {len(got)}: {' '.join(sorted(got, key=lambda x: rec[x]['seq']))}; the guard fails until a notebook batch or HOLD names them (check_active_set.py)")
    if pins:
        print(f"WARNING: {pins} were interval-legacy children (archive key interval_legacy_pins): generation refuses them until their pins are put back in create_cases.py INTERVAL_LEGACY_CONTROLDICT_SHA256 with INTERVAL_LEGACY_MAP_SHA256 recomputed")
    return sorted(got)


# ---- self-test --------------------------------------------------------------------------------------------------------------------------------------------------------------------

def scratch_root(dst: Path, src: Path = active_set.WS, full: bool = False) -> Path:
    """The files apply and the guard read, copied: controls, notebook, archive (when there is one), run records, queue, design. `full`: the retired children are revived into the copy (the tree as it stood
    BEFORE the retirement, as far as the controls go), so apply, the guard's positive-failure controls and the round trip can be tested on a tree that still has something to retire."""
    for rel in (active_set.CONTROLS, active_set.NOTEBOOK, "research/FUTURE_WORK_QUEUE.md", "research/designs/2026-11-25-active-set-release.md", ARCHIVE.as_posix()):
        if (src / rel).is_file():
            (dst / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src / rel, dst / rel)
    (dst / "research" / "runs").mkdir(parents=True, exist_ok=True)
    for p in (src / "research" / "runs").glob("*.md"):
        shutil.copy2(p, dst / "research" / "runs" / p.name)
    (dst / "packages").mkdir(exist_ok=True)
    (dst / "packages" / "fake_release.zip").write_bytes(b"not a real zip, hashed only")
    if full and (dst / ARCHIVE).is_file() and load_archive(dst / ARCHIVE)["children"]:
        revive(dst, [], True)
    return dst


def self_test() -> int:
    bad = []

    def check(ok, what):
        print(("ok   " if ok else "FAIL ") + what)
        if not ok:
            bad.append(what)
    hold, staged = None, None      # the copied notebook's own HOLD_BATCHES and STAGED_BATCHES: a spelt pair went stale when BATCH 108 was staged (2026-12-05)
    with tempfile.TemporaryDirectory(prefix="retire-") as tmp:
        root = scratch_root(Path(tmp) / "w", full=True)
        c0 = (root / active_set.CONTROLS).read_bytes()
        p = apply(root, root / "packages" / "fake_release.zip", "digest-test", "2026-01-01", hold, staged)
        live_c = active_set.WS / active_set.CONTROLS     # the live archive is the inverse of the live retirement: every archived child revived, then retired again, gives the live controls byte for byte (compared with the live file, not with a logged sha: a later retirement or a new child moves any logged one)
        if (active_set.WS / ARCHIVE).is_file():
            check((root / active_set.CONTROLS).read_bytes() == live_c.read_bytes(), f"the live archive revives and re-retires to the live controls file (sha256 {_sha((root / active_set.CONTROLS).read_bytes())[:12]} == {_sha(live_c.read_bytes())[:12]})")
        n_new = len(json.loads((root / active_set.CONTROLS).read_text())["children"])
        check(n_new == len(p["r"]["active"]) and n_new < len(json.loads(c0)["children"]), f"apply leaves exactly the active children ({n_new} of {len(json.loads(c0)['children'])})")
        arc = load_archive(root / ARCHIVE)
        check(len(arc["children"]) == len(p["retire"]) and all(c["last_release"]["sha8"] and "run_release" in c for c in arc["children"]), "every retired child carries last_release and run_release")
        check(all(c["run_release"] == "UNKNOWN" or isinstance(c["run_release"], dict) for c in arc["children"]), f"run_release is a value or UNKNOWN ({sum(c['run_release'] == 'UNKNOWN' for c in arc['children'])} UNKNOWN of {len(arc['children'])})")
        again = plan(root, hold, staged)
        check(not again["retire"] and not again["series"] and not again["pairs"], "plan after apply lists nothing to retire")
        revive(root, [], True)
        c1 = (root / active_set.CONTROLS).read_bytes()
        check(c1 == c0, f"apply then revive --all gives a byte-identical controls file ({len(c0)} bytes, sha256 {_sha(c0)[:12]})")
        check(not load_archive(root / ARCHIVE)["children"], "the archive is empty after revive --all")
        # revive of one id brings its closure: the id is the first archived child that has an archived create_cases parent (read from the generator's own table and the fixture's archive, not named here)
        apply(root, root / "packages" / "fake_release.zip", "digest-test", "2026-01-01", {93: "x"}, ())
        parent = dict(active_set.generator_tables()["pairs"])
        archived = [c["child_id"] for c in load_archive(root / ARCHIVE)["children"]]
        target = next(i for i in archived if parent.get(i) in archived)
        before = {c["child_id"] for c in json.loads((root / active_set.CONTROLS).read_text())["children"]}
        got = revive(root, [target], False)
        ids = [c["child_id"] for c in json.loads((root / active_set.CONTROLS).read_text())["children"]]
        check(target in ids and parent[target] in ids and len(got) > 1 and set(ids) == before | set(got) and len(ids) == len(before) + len(got), f"revive of one archived child restores it with the retired children it needs (+{len(ids) - len(before)}: closure by value and parent tables)")
        # a changed archive byte: refused
        revive(root, [], True)
        apply(root, root / "packages" / "fake_release.zip", "digest-test", "2026-01-01", {93: "x"}, ())
        arch = (root / ARCHIVE).read_bytes()
        for what, k in (("a letter inside a stored child text", arch.index(b'"child_id"', arch.index(b'"text"')) + 6), ("a space between tokens", arch.index(b"\n ") + 1)):
            (root / ARCHIVE).write_bytes(arch[:k] + bytes([arch[k] ^ 0x01]) + arch[k + 1:])
            cb = (root / active_set.CONTROLS).read_bytes()
            try:
                revive(root, [], True)
                ok = False
            except SystemExit as e:
                ok = "REFUSED" in str(e) and (root / active_set.CONTROLS).read_bytes() == cb
            check(ok, f"one flipped archive byte ({what}) -> revive refuses and leaves the controls untouched")
    # the notebook mover on a synthetic launch cell: rows of a non-pending batch go (with the comment lines above them), the live rows stay byte for byte, a second pass changes nothing
    src = "\n".join(['BATCHES = {', '    # the row of batch 1', '    1: ("a b", 1.0, "x"),', '    2: ("c", 1.0, "y"),', '}', 'LAUNCHES = {', '    1: {1: ("a", 1.0), 2: ("b", 1.0)},', '    2: {1: ("c", 1.0)},', '}',
                      'ONE_CORE_BATCHES = (1, 2)', "# RESTART_OPTIONAL: batch 1 is a chain", 'RESTART_OPTIONAL = {1: (1,)}', "PROBE_RUNS = {(1, 1): ('a', 'b', 'x', '1', 1, 2),", "              (2, 1): ('c', 'a', 'x', '1', 1, 2)}",
                      '# RETIRED_BATCHES: old text', "RETIRED_BATCHES = {}", 'STAGED_BATCHES = (1,)', '# BATCH 1 is the old one', '# (continued)', '# BATCH 2 is the new one', 'BATCH = 2', ""])
    last = {"sha8": "deadbeef", "tag": "digest-test"}
    new, rec = retire_notebook_cell(src, {2}, {}, (), "2026-01-01", last)
    ns: dict = {}
    exec(new, ns)
    again, rec2 = retire_notebook_cell(new, {2}, {}, (), "2026-01-01", last)
    check(sorted(ns["BATCHES"]) == [2] and sorted(ns["LAUNCHES"]) == [2] and ns["ONE_CORE_BATCHES"] == (2,) and list(ns["PROBE_RUNS"]) == [(2, 1)] and "RESTART_OPTIONAL" not in ns and ns["STAGED_BATCHES"] == () and ns["HOLD_BATCHES"] == {}
          and sorted(ns["RETIRED_BATCHES"]) == [1] and "BATCH 1 is the old one" not in new and "the row of batch 1" not in new and "BATCH 2 is the new one" in new and rec[1]["children"] == ["a", "b"] and "LAUNCHES" in rec[1]["tables"],
          "the notebook mover keeps the live rows, drops a retired batch's rows, tables, comments and records them")
    check(again == new and not rec2, "the notebook mover is idempotent (a second pass changes nothing)")
    print("retire_children self-test:", "FAIL" if bad else "PASS")
    return 1 if bad else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("plan", "apply", "revive"):
        s = sub.add_parser(name)
        active_set.add_args(s)
        if name == "apply":
            s.add_argument("--zip", type=Path, default=None, help="the release zip every retired child is anchored to (default packages/AM2020_main_case_colab_package.zip)")
            s.add_argument("--tag", default=None, help="its tag (default: EXPECTED_TAG of the notebook)")
            s.add_argument("--on", default=time.strftime("%Y-%m-%d"))
        if name == "revive":
            s.add_argument("ids", nargs="*")
            s.add_argument("--all", action="store_true")
    sub.add_parser("self-test")
    a = ap.parse_args(argv)
    if a.cmd == "self-test":
        return self_test()
    hold, staged = active_set.parse_overrides(a.hold, a.staged)
    if a.cmd == "plan":
        print_plan(plan(a.root, hold, staged, a.also), a.root)
    elif a.cmd == "apply":
        z = a.zip or a.root / "packages" / "AM2020_main_case_colab_package.zip"
        tag = a.tag or re.search(r"EXPECTED_TAG = '([^']+)'", (a.root / active_set.NOTEBOOK).read_text()).group(1)
        apply(a.root, z, tag, a.on, hold, staged, a.also)
    else:
        revive(a.root, a.ids, a.all)
    return 0


if __name__ == "__main__":
    sys.exit(main())
