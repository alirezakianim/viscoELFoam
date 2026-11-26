#!/usr/bin/env python3
"""The ACTIVE set of the main case: the ONE place that computes it (design research/designs/2026-11-25-active-set-release.md; report 11 section 1 with 12 C1, C2, C11).

    ACTIVE = closure(children of BATCH + STAGED_BATCHES + HOLD_BATCHES)

  roots     the ids of the notebook BATCHES rows of every pending batch (BATCH, STAGED_BATCHES, HOLD_BATCHES)
  edges     (1) any string value of an active child that equals another child id (restart_source_child, mm_seed_child, restart_from_child, repeats_child, ... no field list)
            (2) a pair-table entry (s25_paired_comparisons, s25_rt1_pairs, y_rt_pairs) holding an active child: every child of the entry
            (3) the parent-pair tables of create_cases.py, IMPORTED from it (S18P_PARENT_PAIRS, FSF_PARENT_PAIRS, XU_PARENT for XU_SERIES, WIDE_SOFT_PARENT): child -> parent
            (4) SERIES: the series of every active child, and y_plug_verdict.series.<plug series>.flow_gate_series for an active plug series (create_cases.y_plug_verdict_refusal L2500-2506)
  HOLD_BATCHES is read from the notebook when it has the literal; `--hold B=REFERENCE` and `--staged A,B` override it (the retirement commit has not put them in the notebook yet).

    python3 -B scripts/active_set.py [--list | --why | --json] [--root DIR] [--hold 93='2026-11-25 (hold)'] [--staged '']
Runs under /usr/bin/python3 (3.9, no numpy), like the release.
"""
from __future__ import annotations

import argparse
import ast
import importlib.util
import json
import sys
from pathlib import Path

WS = Path(__file__).resolve().parents[1]
CASE = "cases/AM2020_planar_mural_detachment"
NOTEBOOK = "notebooks/AM2020_main_case_colab.ipynb"
CONTROLS = CASE + "/constant/mainCaseControls.json"
PAIR_TABLES = ("s25_paired_comparisons", "s25_rt1_pairs", "y_rt_pairs")
# the notebook tables keyed by a batch number (or (batch, launch)); RETIRED_BATCHES is the record, not a live table
BATCH_TABLES = ("BATCHES", "LAUNCHES", "ONE_CORE_BATCHES", "LAUNCH_CONCURRENCY", "REFERENCE_LIBRARY_BY_BATCH", "REFERENCE_LIBRARY_BY_LAUNCH", "RESTART_LAUNCHES", "RESTART_OPTIONAL",
                "SEED_LAUNCHES", "PROBE_LAUNCHES", "PROBE_RUNS", "LAUNCH_PAIRS")
EXTRA_NAMES = BATCH_TABLES + ("HOLD_BATCHES", "STAGED_BATCHES", "BATCH", "RETIRED_BATCHES")


def _selector_names() -> tuple:
    sys.path.insert(0, str(WS / "scripts"))
    import check_notebook_batch_selector as sel          # NAMES: the literals (tags, digests) the tables are built from
    return tuple(sel.NAMES)


def notebook_names(root: Path) -> dict:
    """The notebook's top-level literal assignments of the batch tables, executed in order (the selector's own rule: nothing else runs); a name a fixture lacks is skipped."""
    nb = json.loads((root / NOTEBOOK).read_text())
    cells = ["".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code" and "# >>> launch_plan" in "".join(c["source"])]
    if len(cells) != 1:
        raise SystemExit(f"active_set: {len(cells)} notebook code cells carry `# >>> launch_plan`; exactly one must")
    want = set(_selector_names()) | set(EXTRA_NAMES)
    ns: dict = {}
    for node in ast.parse(cells[0]).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name) and node.targets[0].id in want:
            try:
                exec(compile(ast.Module([node], []), "notebook", "exec"), ns)
            except NameError:
                continue
    for need in ("BATCH", "BATCHES"):
        if need not in ns:
            raise SystemExit(f"active_set: the notebook cell has no top-level `{need} = ...`")
    return ns


_GEN: dict = {}


def generator_tables() -> dict:
    """The parent-pair tables of create_cases.py, imported (no copied ids). Always the workspace's generator: the tables are code, the root under test holds data."""
    if not _GEN:
        scripts = WS / CASE / "scripts"
        sys.path.insert(0, str(scripts))
        spec = importlib.util.spec_from_file_location("create_cases_for_active_set", scripts / "create_cases.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _GEN.update({
            "pairs": [(t[0], t[1]) for t in tuple(mod.S18P_PARENT_PAIRS) + tuple(mod.FSF_PARENT_PAIRS)] + list(dict(mod.WIDE_SOFT_PARENT).items()),
            "xu_series": tuple(mod.XU_SERIES), "xu_parent": mod.XU_PARENT, "plug_series": tuple(mod.Y_PLUG_SERIES),
        })
    return _GEN


def _strings(x, skip_top_key: str = ""):
    if isinstance(x, str):
        yield x
    elif isinstance(x, dict):
        for k, v in x.items():
            if k != skip_top_key:
                yield from _strings(v)
    elif isinstance(x, (list, tuple)):
        for v in x:
            yield from _strings(v)


def compute(root: Path = WS, hold=None, staged=None, also=()) -> dict:
    """-> dict: pending, hold, staged, roots, active (controls order), missing, why, series, extra, extra_series, controls, ns."""
    ns = notebook_names(root)
    controls = json.loads((root / CONTROLS).read_text())
    batch = int(ns["BATCH"])
    staged = tuple(int(b) for b in (ns.get("STAGED_BATCHES", ()) if staged is None else staged))
    hold = {int(k): v for k, v in (ns.get("HOLD_BATCHES", {}) if hold is None else hold).items()}
    pending = list(dict.fromkeys([batch, *staged, *hold]))
    rows = {int(k): v[0] for k, v in ns["BATCHES"].items()}
    kids = {c["child_id"]: c for c in controls["children"]}
    order = [c["child_id"] for c in controls["children"]]
    gen = generator_tables()
    why: dict = {}
    missing: dict = {}
    queue = []

    def need(cid, reason):
        if cid in kids:
            if cid not in why:
                why[cid] = reason
                queue.append(cid)
        elif cid not in missing:
            missing[cid] = reason

    for b in pending:
        for cid in rows.get(b, "").split():
            need(cid, f"batch {b}" + (" (BATCH)" if b == batch else " (STAGED)" if b in staged else " (HOLD)"))
    for cid in also:
        need(cid, "--also (a test aid: the notebook has no such list)")
    roots = dict(why)
    parent = dict(gen["pairs"])
    pair_entries = [e for t in PAIR_TABLES for e in controls.get(t, [])]
    while queue:
        cid = queue.pop(0)
        c = kids[cid]
        for s in _strings(c, skip_top_key="child_id"):
            if s in kids and s != cid:
                need(s, f"value of {cid}")
        for key, v in c.items():          # a link field that names no child is a MISSING dependency (the closure above cannot see it: it only follows ids that exist)
            if key.endswith("_child") and not key.startswith("_") and isinstance(v, str) and v not in kids:
                need(v, f"{key} of {cid}")
        if cid in parent:
            need(parent[cid], f"parent of {cid} (create_cases parent-pair table)")
        if c["series"] in gen["xu_series"]:
            need(gen["xu_parent"], f"XU_PARENT of {cid}")
        for e in pair_entries:
            ids = [s for s in _strings(e) if s in kids]
            if cid in ids:
                for s in ids:
                    need(s, f"pair-table entry of {cid}")
    series = {kids[i]["series"] for i in why}
    pv = controls.get("y_plug_verdict", {}).get("series", {})
    for s in sorted(series & set(gen["plug_series"])):
        if s in pv:
            series.add(pv[s]["flow_gate_series"])
    active = [i for i in order if i in why]
    return {"pending": pending, "batch": batch, "staged": staged, "hold": hold, "roots": roots, "active": active, "missing": missing, "why": why, "series": series,
            "extra": [i for i in order if i not in why], "extra_series": [s for s in controls["series"] if s not in series], "controls": controls, "ns": ns, "rows": rows}


def parse_overrides(hold_args, staged_arg):
    hold = None
    if hold_args:
        hold = {}
        for h in hold_args:
            k, _, ref = h.partition("=")
            hold[int(k)] = ref
    staged = None if staged_arg is None else tuple(int(x) for x in staged_arg.replace(",", " ").split())
    return hold, staged


def add_args(ap):
    ap.add_argument("--root", type=Path, default=WS, help="the workspace to read (default: this one); a scratch copy in the self-tests")
    ap.add_argument("--hold", action="append", metavar="B=REF", help="override HOLD_BATCHES (repeatable); omit to read the notebook's")
    ap.add_argument("--staged", default=None, metavar="A,B", help="override STAGED_BATCHES ('' = none)")
    ap.add_argument("--also", action="append", default=[], metavar="ID", help="an extra root child (a test aid only; no notebook list carries it)")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    add_args(ap)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--list", action="store_true", help="the active ids, one per line, in controls order")
    g.add_argument("--why", action="store_true", help="id, series, reason")
    g.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    hold, staged = parse_overrides(a.hold, a.staged)
    r = compute(a.root, hold, staged, a.also)
    if a.list:
        print("\n".join(r["active"]))
    elif a.json:
        print(json.dumps({k: (sorted(v) if isinstance(v, set) else v) for k, v in r.items() if k not in ("controls", "ns", "rows")}, indent=1, default=str))
    else:
        print(f"pending batches: BATCH {r['batch']}, STAGED {list(r['staged'])}, HOLD {sorted(r['hold'])}")
        print(f"ACTIVE {len(r['active'])} children, {len(r['series'])} series; missing from the controls: {sorted(r['missing']) or 'none'}")
        if a.why:
            kid = {c['child_id']: c['series'] for c in r["controls"]["children"]}
            for i in r["active"]:
                print(f"  {i:<18} {kid[i]:<10} {r['why'][i]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
