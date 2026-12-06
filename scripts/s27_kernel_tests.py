#!/usr/bin/env python3
"""S27 kernel tests and their planted negatives (design research/designs/
2026-10-20-S27-ghost-network.md rev. 2 + amendment 2.1, section 6 "Offline",
R2, R3, R4b; docket research/investigations/20261020-0606-20261019-b86-l23-
session1/).

Runs, against the LIVE kernel headers in user-applications/
phaseClotAxisymmetricFluid/:
  scripts/s27_dt_kernel_test.cpp     K1-D, K1-B, E (and E with FE traps on);
  scripts/s27_block_kernel_test.cpp  K2-C (UMFPACK, as check_s19_block_coupled).
Then plants every negative -- a mutated COPY of a kernel header and/or a -D
switch of the test -- and requires each to FAIL (exit 1 with a FAIL line, or,
for the FE negative, death by signal). The live tree is never written.

Optional: --shipped-kernel-dir DIR (default: the pre-S27 backup
../OpenFoam_blood_archive/solver_backups/2026-10-20_pre_S27, if present)
compares K2-C's all-skeleton digests with the pre-S27 kernel (bitwise).
S47 (design 2026-12-05-S47 section 2.2): the live final solve is refined
only when its residual fails the stale-redo pair, while the pre-S27 kernel
always refined it, so the live side of that comparison is built with the
refined repeat forced (a copy; the design's red team: the repeat returns
today's answer bitwise). The comparison judges the mask, not the solve.

Exit 0: every expectation met. 1: one is not. 2: setup (no compiler output,
no UMFPACK).
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KDIR = ROOT / "user-applications/phaseClotAxisymmetricFluid"
DT_TEST = ROOT / "scripts/s27_dt_kernel_test.cpp"
BLK_TEST = ROOT / "scripts/s27_block_kernel_test.cpp"
DEFAULT_SHIPPED = ROOT.parent / "OpenFoam_blood_archive/solver_backups/2026-10-20_pre_S27"
KERNELS = ("dtBoundKernel.H", "fibreReleaseKernel.H", "networkPressureKernel.H", "blockCoupledKernel.H")


def trap_flags() -> list[str]:
    ver = subprocess.run(["c++", "--version"], capture_output=True, text=True).stdout
    return ["-ffp-exception-behavior=maytrap"] if "clang" in ver else []


def umfpack() -> tuple[Path, Path] | None:
    roots = [os.environ.get("SUITESPARSE_ROOT", ""), str(Path.home() / ".cache/openfoam_blood/suitesparse"), "/usr"]
    for r in filter(None, roots):
        rp = Path(r)
        inc = rp / "include/suitesparse"
        if (inc / "umfpack.h").is_file():
            for lib in (rp / "lib", rp / "lib/x86_64-linux-gnu", rp / "lib64"):
                if any(lib.glob("libumfpack.*")):
                    return inc, lib
    return None


def kernel_copy(tmp: Path, mutations: dict[str, list[tuple[str, str]]], src: Path = KDIR) -> Path:
    """Copy the kernel headers to tmp/k, applying (anchor, replacement) edits;
    every anchor must occur exactly once."""
    d = tmp / "k"
    d.mkdir(exist_ok=True)
    for name in KERNELS:
        text = (src / name).read_text()
        for anchor, repl in mutations.get(name, []):
            n = text.count(anchor)
            if n != 1:
                raise SystemExit(f"anchor in {name} occurs {n} times, not 1: {anchor!r}")
            text = text.replace(anchor, repl, 1)
        (d / name).write_text(text)
    return d


def build_run(test: Path, kdir: Path, tmp: Path, flags: list[str], defines: list[str], uf=None) -> tuple[int | None, str]:
    exe = tmp / ("t_" + test.stem)
    cmd = ["c++", "-std=c++14"] + flags + ["-ffp-contract=off"] + [f"-D{d}" for d in defines] + ["-I", str(kdir)]
    if uf:
        cmd += ["-I", str(uf[0])]
    cmd += [str(test), "-o", str(exe)]
    if uf:
        cmd += ["-L", str(uf[1]), "-lumfpack", f"-Wl,-rpath,{uf[1]}"]
        if sys.platform.startswith("linux"):
            cmd += ["-ldl"]
    b = subprocess.run(cmd, capture_output=True, text=True)
    if b.returncode != 0:
        return None, b.stdout + b.stderr
    r = subprocess.run([str(exe)], capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


SLOPE = "    return wPi*dpda*(a >= phi0 ? 1.0 : iS);"
RATIO = "    const bool has = den > 0;\n    const double d = has ? den : 1.0;\n    const double v = num/d;\n    return has ? v : -1.0;"
REFTH = ("    const bool fits = ref < t*1e300;\n    const double d = fits ? t : 1.0;\n    const double v = ref/d;\n"
         "    return has ? (fits ? v : 1e300) : -1.0;")
MAPG = "    if (writeAlign || binder < 0 || binder > 7)"
PRED = "    return c.isSkel[o] && c.isSkel[n];"
SITES = {
    "matrixInterior": ("        if (skeletonFaceCorrected(c, o, n))\n        {\n            cst += c.cEf[f]*",
                       "        if (true)\n        {\n            cst += c.cEf[f]*"),
    "matrixBoundary": ("        if (skeletonFaceCorrected(c, P, P))\n        {\n            cst += c.bCE[bf]",
                       "        if (true)\n        {\n            cst += c.bCE[bf]"),
    "postInterior": ("        if (!skeletonFaceCorrected(c, o, n))\n        {\n            s.El[f] = 0;",
                     "        if (false)\n        {\n            s.El[f] = 0;"),
    "postBoundary": ("        if (!skeletonFaceCorrected(c, P, P))\n        {\n            s.bEl[bf] = 0;",
                     "        if (false)\n        {\n            s.bEl[bf] = 0;"),
}
UNMASKED = [(PRED, "    (void)c; (void)o; (void)n;\n    return true;")]
# S47 section 2.2's accept test on the unrefined final solve; forced true, the final solve is refined as before S47
S47_REFINE = ("    if (finalRes > LU::staleRedoLinRes || finalResScaled > LU::staleRedoLinResScaled)\n", "    if (true)\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shipped-kernel-dir", type=Path, default=DEFAULT_SHIPPED)
    args = ap.parse_args()
    uf = umfpack()
    rows: list[tuple[str, bool, str]] = []

    def expect_pass(tag, rc, out, marker):
        ok = rc == 0 and marker in out and "FAIL" not in out
        rows.append((tag, ok, f"exit {rc}"))
        if not ok:
            print(out[-3000:])
        return ok

    def expect_fail(tag, rc, out, marker):
        fl = [l for l in out.splitlines() if l.startswith("FAIL")]
        ok = rc == 1 and marker not in out and len(fl) > 0
        rows.append((tag, ok, f"exit {rc}; {len(fl)} FAIL: " + (fl[0][:110] if fl else (out[-200:] if rc is None else ""))))
        return ok

    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        DTM, BKM = "S27 DT KERNEL TEST PASSED", "S27 BLOCK KERNEL TEST PASSED"

        def dt(name, muts=None, defines=(), flags=("-O2",)):
            sub = tmp / name
            sub.mkdir()
            return build_run(DT_TEST, kernel_copy(sub, muts or {}), sub, list(flags), list(defines))

        def blk(name, muts=None, defines=(), src=KDIR):
            sub = tmp / name
            sub.mkdir()
            return build_run(BLK_TEST, kernel_copy(sub, muts or {}, src), sub, ["-O2"], list(defines), uf)

        # ---- K1-D, K1-B, E on the live kernel ----
        rc, out = dt("live")
        expect_pass("live: K1-D K1-B E (-O2)", rc, out, DTM)
        for fl in (["-O0"] + trap_flags(), ["-O3"] + trap_flags(), ["-O2"]):
            rc, out = dt("fe" + "".join(fl).replace("=", "_"), defines=["S27_FE_TRAPS"], flags=fl)
            ok = rc == 0 and "FE traps enabled" in out and DTM in out
            rows.append((f"live E with FE traps {' '.join(fl)}: no trap at theta = 0", ok, f"exit {rc}"))
        # the traps are live: an unguarded ratio dies at theta = 0
        rc, out = dt("feNeg", {"dtBoundKernel.H": [(RATIO, "    return num/den;")]}, ["S27_FE_TRAPS"], ["-O0"] + trap_flags())
        rows.append(("NEG E unguarded ratio num/den, FE traps on: dies by signal", rc is not None and rc < 0,
                     f"exit {rc} (negative = signal)"))
        rc, out = dt("feNegRT", {"dtBoundKernel.H": [(REFTH, "    return theta > 0 ? ref/theta : -1.0;")]},
                     ["S27_FE_TRAPS"], ["-O0"] + trap_flags())
        rows.append(("NEG E R-E2 unguarded ref/theta (denormal theta), FE traps on: dies by signal",
                     rc is not None and rc < 0, f"exit {rc} (negative = signal)"))
        rc, out = dt("neMap", {"dtBoundKernel.H": [(MAPG, "    if (binder < 0 || binder > 7)")]})
        expect_fail("NEG E minBoundCell ignores writeAlign", rc, out, DTM)
        rc, out = dt("neMax", {"dtBoundKernel.H": [(MAPG, "    if (writeAlign || binder < 0 || binder > 8)")]})
        expect_fail("NEG E minBoundCell reports a cell for dtMax", rc, out, DTM)
        # ---- K1-D negatives ----
        for tag, repl in (("iS on both branches", "    return wPi*dpda*(a >= phi0 ? iS : iS);"),
                          ("branches reversed", "    return wPi*dpda*(a >= phi0 ? iS : 1.0);"),
                          ("'>' for '>='", "    return wPi*dpda*(a > phi0 ? 1.0 : iS);"),
                          ("do nothing (shipped wPi*dpda)", "    (void)a; (void)phi0; (void)iS;\n    return wPi*dpda;")):
            rc, out = dt("d" + str(abs(hash(tag))), {"dtBoundKernel.H": [(SLOPE, repl)]})
            expect_fail(f"NEG K1-D {tag}", rc, out, DTM)
        rc, out = dt("plantA", defines=["S27_PLANT_A"])
        expect_fail("NEG K1-D planted A (weight on thetaIntact at the force)", rc, out, DTM)
        # ---- K1-B negatives ----
        rc, out = dt("k1bShip", defines=["S27_K1B_SHIPPED"])
        expect_fail("NEG K1-B shipped gate ref*iS", rc, out, DTM)
        rc, out = dt("k1bMax", defines=["S27_K1B_MAX"])
        expect_fail("NEG K1-B max(thI, ref*iS)", rc, out, DTM)

        # ---- K2-C ----
        if uf is None:
            rows.append(("K2-C: UMFPACK not found (SUITESPARSE_ROOT)", False, "setup"))
        else:
            rc, out = blk("blive")
            expect_pass("live: K2-C", rc, out, BKM)
            rc, out = blk("bliveRefined", {"blockCoupledKernel.H": [S47_REFINE]})
            expect_pass("live: K2-C with S47's refined repeat forced", rc, out, BKM)
            liveDig = re.findall(r"^DIGEST (\S+) (\S+)$", out, re.M)
            rc, out = blk("bnone", {"blockCoupledKernel.H": UNMASKED})
            expect_fail("NEG K2-C do nothing (no mask)", rc, out, BKM)
            for s in SITES:
                rc, out = blk("b1" + s, {"blockCoupledKernel.H": [SITES[s]]})
                expect_fail(f"NEG K2-C mask removed at ONE site: {s}", rc, out, BKM)
            for s in SITES:
                others = [SITES[o] for o in SITES if o != s]
                rc, out = blk("bonly" + s, {"blockCoupledKernel.H": others})
                expect_fail(f"NEG K2-C mask at ONLY one site: {s}", rc, out, BKM)
            rc, out = blk("bzero", {"blockCoupledKernel.H": UNMASKED}, ["S27_NEG_ZERO_FSIGE"])
            expect_fail("NEG K2-C coef.fSigE zeroed in place of El", rc, out, BKM)
            rc, out = blk("bpi", {"blockCoupledKernel.H": UNMASKED}, ["S27_NEG_PI_ONLY"])
            expect_fail("NEG K2-C El_Pi-only mask (El_sigma != 0)", rc, out, BKM)
            rc, out = blk("bpre", None, ["S27_NEG_MASK_BEFORE_RECONSTRUCT"])
            expect_fail("NEG K2-C mask applied BEFORE reconstruct (FelB moves)", rc, out, BKM)
            shp = args.shipped_kernel_dir
            if (shp / "blockCoupledKernel.H").is_file():
                # S30: the pre-S27 kernel takes the pre-S30 solveStep call.
                rc, out = blk("bship", None, ["S27_PRE_S30_KERNEL"], shp)
                shipDig = re.findall(r"^DIGEST (\S+) (\S+)$", out, re.M)
                expect_fail("NEG K2-C the pre-S27 kernel itself", rc, out, BKM)
                ok = len(liveDig) == 2 and liveDig == shipDig
                rows.append(("K2-C all-skeleton digests (S47 refined repeat forced) == pre-S27 kernel (bitwise)", ok,
                             f"live {liveDig} pre {shipDig}"))
            else:
                rows.append(("K2-C all-skeleton digests vs pre-S27 kernel: SKIPPED (no " + str(shp) + ")", True, "skipped"))

    for tag, ok, note in rows:
        print(f"{'OK  ' if ok else 'BAD '} {tag} -- {note}")
    bad = sum(1 for _, ok, _ in rows if not ok)
    print(f"S27 KERNEL TESTS: {len(rows) - bad} of {len(rows)} expectations met")
    if uf is None:
        return 2
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
