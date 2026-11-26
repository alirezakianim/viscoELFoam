#!/usr/bin/env python3
"""A module-level name read before the statement that binds it, in any code cell of the main-case notebook (OI-142; docket 20261125-0435-release-time, report 16, design rev. 1a).

Release 93bfa33a stopped BATCH 96's first launch with `NameError: name 'BATCH' is not defined`: the gate-script extraction (`if BATCH == 96:`, retired with that batch) stood a few lines ABOVE `BATCH = 96`, in the same cell.
Every selector and every dry-run section reads the notebook by AST or by name, none executes a cell in order, so nothing saw it. This walks each code cell's top-level statements in order and reports
a Name loaded by a statement (function and lambda bodies run later and are skipped; their decorators and defaults run now and are read) that no EARLIER statement of the notebook has bound:
  `NAME is read before it is bound`   a later statement binds it  (the OI-142 class)
  `NAME (never bound)`                no statement binds it       (a typo, or a deleted constant that one reader still names)
Builtins, `get_ipython`, `__file__` and `__name__` count as bound; cell magics and shell lines (`!`, `%`) are skipped. Cells run in notebook order, so a name bound in cell 2 is bound in cell 3.

  python3 -B scripts/check_notebook_cell_order.py [NOTEBOOK]     exit 0 = no hit, 1 = hits (cell, line, name), 2 = unreadable notebook
  python3 -B scripts/check_notebook_cell_order.py --self-test    synthetic read-before-bind / never-bound / lazy-body / default-argument cases, then the live notebook with a read of BATCH planted above
                                                                  `BATCH = ...` (it must be reported), then the live notebook (it must be clean). Pure Python, no network.
"""
from __future__ import annotations

import ast
import builtins
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / "notebooks" / "AM2020_main_case_colab.ipynb"
# the OI-142 defect is planted by putting a statement that reads BATCH on the line above `BATCH = n` (the gate-script extraction of BATCH 96, the block that stood there in release 93bfa33a, was retired with that batch)
OI142_PLANT = "if BATCH:      # OI-142 planted by the self-test: BATCH is read above its assignment\n    pass\n"
BATCH_LINE = re.compile(r"(?m)^BATCH = \d+$")


def binds(node):
    out = set()
    for n in ast.walk(node):
        if isinstance(n, ast.Name) and isinstance(n.ctx, (ast.Store, ast.Del)):
            out.add(n.id)
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out.add(n.name)
        elif isinstance(n, ast.alias):
            out.add((n.asname or n.name).split(".")[0])
        elif isinstance(n, ast.ExceptHandler) and n.name:
            out.add(n.name)
    return out


def eager_loads(node):
    """Names read when the statement runs: function and lambda bodies run later and are skipped."""
    out = []

    def walk(n):
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
            for d in getattr(n, "decorator_list", []):
                walk(d)
            a = n.args
            for d in a.defaults + [k for k in a.kw_defaults if k]:
                walk(d)
            return
        if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load):
            out.append((n.id, n.lineno))
        for c in ast.iter_child_nodes(n):
            walk(c)

    walk(node)
    return out


def check_cells(sources):
    """sources: the code cells' texts in notebook order -> [(cell index, line, message)]."""
    bound = set(dir(builtins)) | {"get_ipython", "__file__", "__name__"}
    hits = []
    for ci, src in enumerate(sources):
        src = "\n".join(("pass" if l.lstrip().startswith(("!", "%")) else l) for l in src.splitlines())
        tree = ast.parse(src)
        later = set()
        for st in tree.body:
            later |= binds(st)
        for st in tree.body:
            local = binds(st)      # a comprehension target or a walrus inside the statement itself
            for name, line in eager_loads(st):
                if name in bound or name in local:
                    continue
                hits.append((ci, line, f"{name} is read before it is bound" if name in later else f"{name} (never bound)"))
            bound |= local
    return hits


def code_sources(nb_path):
    nb = json.loads(Path(nb_path).read_text())
    return [(i, "".join(c["source"])) for i, c in enumerate(nb["cells"]) if c["cell_type"] == "code"]


def check(nb_path):
    cells = code_sources(nb_path)
    return [(cells[k][0], line, msg) for k, line, msg in check_cells([s for _i, s in cells])]


def plant_oi142(cell_source: str) -> str:
    """The OI-142 defect: a read of BATCH above `BATCH = ...` (raises if the cell no longer holds exactly one `BATCH = n` line: a negative that mutates nothing proves nothing)."""
    if len(BATCH_LINE.findall(cell_source)) != 1:
        raise SystemExit("self-test: the notebook cell no longer holds exactly one `BATCH = n` line; update BATCH_LINE before trusting this guard")
    b = BATCH_LINE.search(cell_source)
    return cell_source[:b.start()] + OI142_PLANT + cell_source[b.start():]


def self_test() -> int:
    ok = True

    def expect(what, got, want):
        nonlocal ok
        good = got == want
        ok &= good
        print(("PASS " if good else "FAIL ") + what + ("" if good else f": got {got}, wanted {want}"))

    msgs = lambda cells: [m for _c, _l, m in check_cells(cells)]
    expect("a name read before its binding in the same cell", msgs(["if X == 1:\n    pass\nX = 1\n"]), ["X is read before it is bound"])
    expect("the same read after the binding", msgs(["X = 1\nif X == 1:\n    pass\n"]), [])
    expect("a name never bound", msgs(["print(Y)\n"]), ["Y (never bound)"])
    expect("a function body reading a later name (runs later)", msgs(["def f():\n    return Z\nZ = 1\n"]), [])
    expect("a default argument reading a later name (runs now)", msgs(["def f(a=Z):\n    return a\nZ = 1\n"]), ["Z is read before it is bound"])
    expect("a name bound in an earlier cell", msgs(["Q = 1\n", "print(Q)\n"]), [])
    expect("a name bound in a LATER cell", msgs(["print(Q)\n", "Q = 1\n"]), ["Q (never bound)"])
    expect("a shell line is skipped", msgs(["!pip install x\nW = 1\n"]), [])
    expect("a comprehension target is its own", msgs(["R = [i for i in range(3)]\n"]), [])
    if not NOTEBOOK.is_file():
        print(f"FAIL the live notebook {NOTEBOOK} is absent")
        return 1
    cells = code_sources(NOTEBOOK)
    k = next(k for k, (i, s) in enumerate(cells) if BATCH_LINE.search(s))
    planted = [s for _i, s in cells]
    planted[k] = plant_oi142(planted[k])
    got = [m for _c, _l, m in check_cells(planted)]
    expect("the live notebook with a read of BATCH planted above `BATCH = n`", [m for m in got if m.startswith("BATCH ")], ["BATCH is read before it is bound"])
    live = check(NOTEBOOK)
    expect("the live notebook", live, [])
    print("NOTEBOOK CELL ORDER SELF-TEST " + ("PASSED" if ok else "FAILED"))
    return 0 if ok else 1


def main(argv) -> int:
    if argv[:1] == ["--self-test"]:
        return self_test()
    nb = Path(argv[0]) if argv else NOTEBOOK
    if not nb.is_file():
        print(f"no notebook {nb}")
        return 2
    hits = check(nb)
    for ci, line, msg in hits:
        print(f"FAIL {nb.name} cell {ci} line {line}: {msg}")
    print(f"{nb.name}: {len(hits)} use-before-binding hit(s) in {len(code_sources(nb))} code cells")
    return 1 if hits else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
