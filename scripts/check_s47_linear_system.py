#!/usr/bin/env python3
"""S47 guard: the matrix switch (design research/designs/2026-12-05-S47-step-cost-savings-and-benchmark.md rev. 2,
section 2.4 and 6; docket research/investigations/20261204-2130-step-cost/ report 14), asserted on the SOLVER TEXT
(comments stripped, whitespace removed, function bodies cut by symbol, never by line number). The kernel test's K23
(scripts/s19_block_kernel_test.cpp, run by check_s19_block_coupled.py) shows at run time that the hook changes no output
bit and is handed the final right-hand side; this guard pins where and how the solver calls it.

  python3 -B scripts/check_s47_linear_system.py              the live tree (exit 0 pass, 1 fail)
  python3 -B scripts/check_s47_linear_system.py --self-test  each mutant below, on an in-memory copy, must FAIL its own
                                                             property; the unchanged text must pass
  python3 -B scripts/check_s47_linear_system.py --app DIR    the guard on DIR's solver files

Properties
  L1  solveStep calls the hook ONCE, (*dump)(A, rhs, xc, lay, s): after the stale redo and the status return that
      follows it, before s.x is built (the accepted attempt's x, in the solved numbering)
  L2  the hook's type takes const references only, and is solveStep's last parameter, default nullptr
  L3  the writer: the trigger <case>/writeLinearSystem, read before the solve; the eight files at their widths, then
      record.json; the trigger removed AFTER every file is closed; the PHASE_CLOT_LINEAR_SYSTEM line printed after the
      removal, with status=FAILED on a failed write or removal
  L4  both solveStep calls (pardiso and umfpack) pass the hook
Mutants (design section 6): the hook before the redo; the first right-hand side (b0) instead of the final; a non-const
reference in the hook's type; the trigger not removed; the log line before the writes; one solve call without the hook.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "user-applications" / "phaseClotAxisymmetricFluid"
FILES = [("A_rowptr.int32", "A.p"), ("A_col.int32", "A.i"), ("A_val.float64", "A.x"), ("b.float64", "b"),
         ("x.float64", "x"), ("x0.float64", "x0Ls"), ("layout_row.int32", "lay.row"), ("layout_col.int32", "lay.col")]


def squash(t: str) -> str:
    t = re.sub(r"/\*.*?\*/", "", t, flags=re.S)
    t = re.sub(r"//[^\n]*", "", t)
    return re.sub(r"\s+", "", t)


def between(s: str, a: str, b: str) -> str:
    i = s.find(a)
    if i < 0:
        return ""
    j = s.find(b, i + len(a))
    return s[i:j] if j > 0 else ""


def predicates(K: str, C: str) -> dict:
    k, c = squash(K), squash(C)
    P: dict = {}
    step = between(k, "inlinevoidsolveStep(", "constintnBack=s.nBack;")
    call = "if(dump){(*dump)(A,rhs,xc,lay,s);}"
    redo = "blockSolveAttempt(m,c,G,A,b0,lay,nNonOrth,x0,true,lu,s,kc,rhs,xc);}}if(s.status!=LU::statusOk){return;}"
    i_r, i_c, i_x = step.find(redo), step.find(call), step.find("s.x.assign(lay.nFull,0.0);")
    P["L1"] = (step != "" and k.count("(*dump)(") == 1 and step.count(call) == 1 and 0 <= i_r < i_c < i_x
               and i_c == i_r + len(redo))
    P["L2"] = ("typedefstd::function<void(constCsr&A,conststd::vector<double>&b,conststd::vector<double>&x,"
               "constLayout&lay,constStep&s)>SystemDumpFn;" in k
               and "conststd::vector<LsqRow>&L,Pattern&pat,constSystemDumpFn*dump=nullptr)" in step)
    w = between(c, "constfileNamelsTrigger(runTime.path()/\"writeLinearSystem\");", "constblockCoupled::SystemDumpFn*lsDump=")
    puts = [w.find(f'put("{n}",{v});') for n, v in FILES]
    i_rec, i_rm = w.find("rec.close();ok=ok&&rec.good();"), w.find("constboolremoved=rm(lsTrigger);")
    i_log = w.find('Info<<"PHASE_CLOT_LINEAR_SYSTEMtime="')
    P["L3"] = (
        w != "" and c.count('"writeLinearSystem"') == 1 and c.count("PHASE_CLOT_LINEAR_SYSTEM") == 1
        and "static_assert(sizeof(int)==4&&sizeof(double)==8," in w
        and "os.close();ok=ok&&os.good();" in w
        and all(p >= 0 for p in puts) and puts == sorted(puts) and puts[-1] < i_rec < i_rm < i_log
        and 'if(!(ok&&removed)){Info<<"status=FAILED";}' in w[i_log:]
        and 'constwordlsDir("linearSystem_"+Foam::name(runTime.timeIndex()));' in w
        and "constblockCoupled::SystemDumpFn*lsDump=isFile(lsTrigger)?&lsWriter:nullptr;" in c
    )
    i_dump = c.find("constblockCoupled::SystemDumpFn*lsDump=")
    calls = [m.start() for m in re.finditer(r"blockCoupled::solveStep\(", c)]
    P["L4"] = (
        len(calls) == 2 and i_dump >= 0 and all(i_dump < x for x in calls)
        and "blockCoupled::solveStep(bm,coef,nNonOrth,x0,blockPardiso_(),st,blockLsq_,blockPattern_,lsDump);" in c
        and "blockCoupled::solveStep(bm,coef,nNonOrth,x0,blockLU_(),st,blockLsq_,blockPattern_,lsDump);" in c
    )
    return P


def read(app: Path) -> tuple[str, str]:
    return (app / "blockCoupledKernel.H").read_text(), (app / "phaseClotAxisymmetricFluid.C").read_text()


HOOK = "    if (dump)\n    {\n        (*dump)(A, rhs, xc, lay, s);\n    }\n"
FIRST = ("    blockSolveAttempt\n    (\n        m, c, G, A, b0, lay, nNonOrth, x0, rebuild, lu, s, kc, rhs, xc\n    );\n")
LOG = None   # the Info line block of the writer, cut at run time


def move(text: str, block: str, before: str) -> str:
    assert text.count(block) == 1 and text.count(before) == 1, (text.count(block), text.count(before))
    t = text.replace(block, "", 1)
    return t.replace(before, block + before, 1)


def log_block(C: str) -> str:
    a = C.index("        Info<< \"PHASE_CLOT_LINEAR_SYSTEM time=\"")
    b = C.index("        Info<< endl;\n", a) + len("        Info<< endl;\n")
    return C[a:b]


# (property, file, mutate(K or C) -> text, name)
MUTANTS = [
    ("L1", "K", lambda K: K.replace(FIRST, FIRST + HOOK, 1).replace(HOOK + "\n    // ---- S19b", "\n    // ---- S19b", 1),
     "the hook before the redo"),
    ("L1", "K", lambda K: K.replace("(*dump)(A, rhs, xc, lay, s);", "(*dump)(A, b0, xc, lay, s);"),
     "the first right-hand side (b0) instead of the final"),
    ("L2", "K", lambda K: K.replace("        const std::vector<double>& x, const Layout& lay, const Step& s\n",
                                    "        std::vector<double>& x, const Layout& lay, const Step& s\n"),
     "a non-const reference in the hook's type"),
    ("L3", "C", lambda C: C.replace("const bool removed = rm(lsTrigger);", "const bool removed = true;"),
     "the trigger not removed"),
    ("L3", "C", lambda C: move(C, log_block(C), "        put(\"A_rowptr.int32\", A.p);\n"),
     "the log line before the writes"),
    ("L4", "C", lambda C: C.replace("            blockPattern_, lsDump\n        );", "            blockPattern_\n        );"),
     "the pardiso solve call without the hook"),
]


def report(P: dict) -> int:
    for k, v in P.items():
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    return 0 if all(P.values()) else 1


def self_test(app: Path) -> int:
    K, C = read(app)
    base = predicates(K, C)
    if not all(base.values()):
        print("base fails:", [k for k, v in base.items() if not v])
        return 1
    rc = 0
    for prop, which, f, name in MUTANTS:
        Km, Cm = (f(K), C) if which == "K" else (K, f(C))
        if (Km, Cm) == (K, C):
            print(f"  {prop} mutant '{name}': the anchor did not apply  NOT CAUGHT")
            rc = 1
            continue
        fell = [k for k, v in predicates(Km, Cm).items() if not v]
        ok = prop in fell
        print(f"  {prop} mutant '{name}' -> falls {fell}  {'CAUGHT' if ok else 'NOT CAUGHT'}")
        rc |= 0 if ok else 1
    ok = all(predicates(K + "\n// noop\n", C + "\n// noop\n").values())
    print(f"  no-op control: {'passes' if ok else 'FAILS'}")
    rc |= 0 if ok else 1
    print("S47 LINEAR SYSTEM SELF-TEST", "PASSED" if rc == 0 else "FAILED")
    return rc


def main() -> int:
    args = sys.argv[1:]
    app = APP
    if "--app" in args:
        app = Path(args[args.index("--app") + 1])
    if "--self-test" in args:
        return self_test(app)
    rc = report(predicates(*read(app)))
    print("S47 LINEAR SYSTEM GUARD", "PASSED" if rc == 0 else "FAILED")
    return rc


if __name__ == "__main__":
    sys.exit(main())
