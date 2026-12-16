#!/usr/bin/env python3
"""Sapelo2 prebuilt mode (docket 20261211-0956-sapelo2-setup, 20-design C1-C3, C5, C6; red team 21 finding 1).

Runs the runner's real main() against a fake bootstrap (bash/git recorded, nothing installed or built) and a tiny
package zip, with pip, seeding and the children stubbed out. Checks:
  - unset variables: /content and the Drive paths are the old literals; main calls ensure_openfoam and Allwmake,
    writes no "cluster" block and keeps the old build key;
  - prebuilt mode: no ensure_openfoam, no Allwmake; log.Allwmake = build log + ldd transcript and passes assess's
    COMPILE_FAILURE; environment.json "cluster"; solver_so_sha256 in the build key;
  - refusals: wrong sha, stale FOAM_USER_LIBBIN, a copy in FOAM_USER_LIBBIN whose sha differs, undefined symbol,
    missing library, ldd exit != 0 with a clean transcript, wrong OpenFOAM commit, a .so without its sha or without
    AM2020_OPENFOAM_DIR, an OpenFOAM dir with etc/bashrc but no foamRun and one with foamRun but no etc/bashrc, a
    reference library asked for, a relative root;
  - the three stop readers accept OpenFOAM's sigStopAtWriteNow line, still reject a log with neither line, and give
    the clock line the fixed values the pre-change sources gave (sapelo2_build_20261211 backup, read 2026-12-11).
CHECK_PREBUILT_SRC_DIR replaces the scripts directory under test (point it at the backup to see the new tests fail).
Self-contained (no archive reads): it runs at release (scripts/build_main_case_colab_package.sh).
Exit 0 when every check passes."""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import shutil
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(os.environ.get("CHECK_PREBUILT_SRC_DIR") or ROOT / "cases" / "AM2020_planar_mural_detachment" / "scripts")
COMMIT = "18870c24d21c6b982e2cdec27b2f59738cca5f90"
BOOT = "cases/AM2020_paper_cylinder_platelet_initial_condition_gate/scripts/run_platelet_initial_condition_colab.py"
NEW_VARS = ("AM2020_CONTENT_ROOT", "AM2020_RESULTS_ROOT", "AM2020_OPENFOAM_DIR", "AM2020_SOLVER_SO",
            "AM2020_SOLVER_SO_SHA256", "AM2020_SIF_SHA256")
SIGNAL = "sigStopAtWriteNow : setting up write and stop at end of the next iteration\n\n"   # OF-13 sigStopAtWriteNow.C L65-66
CLOCK = "stopAtClockTime(timeIndex=90000): stopping now after writing\n"
GOOD_LDD = "\tlinux-vdso.so.1 (0x00007ffd)\n\tlibfiniteVolume.so => /opt/OpenFOAM-13/platforms/x/lib/libfiniteVolume.so (0x7f)\n"
FAKE_BOOT = r'''
import json, os, shlex, subprocess
from pathlib import Path
OF_LOCAL = Path("/nonexistent/OpenFOAM-13"); OF_BASHRC = OF_LOCAL / "etc" / "bashrc"
EXPECTED_OPENFOAM_COMMIT = "18870c24d21c6b982e2cdec27b2f59738cca5f90"
def _log(kind, text):
    with open(os.environ["FAKE_CALLS"], "a") as f: f.write(json.dumps([kind, text]) + "\n")
def quoted(p): return shlex.quote(str(p))
def ensure_openfoam(): _log("ensure_openfoam", "")
def bash(command, check=True):
    _log("bash", command)
    out, rc = "", 0
    if "unzip" in command:
        r = subprocess.run(["bash", "-c", command], capture_output=True, text=True); out, rc = r.stdout + r.stderr, r.returncode
    elif "echo FOAM_USER_LIBBIN" in command: out = "FOAM_USER_LIBBIN=" + os.environ["FAKE_LIBBIN"] + "\n"
    elif "ldd -r" in command: out, rc = os.environ["FAKE_LDD"], int(os.environ["FAKE_LDD_RC"])
    elif "Allwmake" in command: out = "fake Allwmake ok\n"
    if check and rc: raise RuntimeError(f"fake bash exit {rc}")
    return subprocess.CompletedProcess(command, rc, out, None)
def command_output(*args):
    _log("cmd", " ".join(args)); return os.environ["FAKE_COMMIT"] if "rev-parse" in args else "fake"
def build_environment(): return {"machine": "fake"}
'''
FAILS: list = []


def check(name: str, ok: bool, detail: str = "") -> None:
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail and not ok else ""), flush=True)
    if not ok:
        FAILS.append(name)


def load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class Sentinel(Exception):
    pass


def run_main(tmp: Path, tag: str, env: dict, fake: dict, extra=(), patch=None) -> dict:
    """The runner's main() under `env` (the new variables; others cleared) -> calls, result, environment, log.Allwmake."""
    for k in NEW_VARS:
        os.environ.pop(k, None)
    os.environ.update(env)
    if "AM2020_CONTENT_ROOT" in env:
        Path(env["AM2020_CONTENT_ROOT"]).mkdir(parents=True, exist_ok=True)     # the job script makes it (hpc/jobs/run_child.sbatch)
    calls = tmp / f"{tag}.calls"
    os.environ.update({"FAKE_CALLS": str(calls), "FAKE_COMMIT": COMMIT, "FAKE_LDD": GOOD_LDD, "FAKE_LDD_RC": "0",
                       "FAKE_LIBBIN": str(tmp / tag / "home" / "libbin")})
    os.environ.update(fake)
    runner = load(SRC / "run_main_case_colab.py", f"runner_{tag}")
    runner.s22_mkl_environment = lambda *a, **k: {"mkl_installed": True, "physical_cores": 8}
    runner.stage_seed = lambda *a, **k: None
    if patch:
        patch(runner)

    def stop(*a, **k):
        raise Sentinel("children not run in this check")
    runner.run_children_and_archive = stop
    run_id = "20261211-000000-am2020-main-case"
    argv = sys.argv
    sys.argv = ["runner", "--run-id", run_id, "--package", str(tmp / "pkg.zip"), "--only", "X", "--checkpoint-minutes", "0", *extra]
    try:
        code = runner.main()
    finally:
        sys.argv = argv
    art = runner.RUNS_LOCAL / run_id / "artifacts" / "main_case_v1"
    lines = [json.loads(l) for l in calls.read_text().splitlines()] if calls.is_file() else []
    res = json.loads((art / "runner_result.json").read_text())
    envj = art / "environment.json"
    log = art / "log.Allwmake"
    return {"code": code, "calls": lines, "result": res, "runner": runner,
            "environment": json.loads(envj.read_text()) if envj.is_file() else None,
            "log": log.read_text() if log.is_file() else None,
            "allwmake": [c for k, c in lines if k == "bash" and "Allwmake" in c],
            "ensure": [k for k, _c in lines if k == "ensure_openfoam"]}


def main() -> int:
    for k in NEW_VARS:
        os.environ.pop(k, None)
    colab = load(SRC / "run_main_case_colab.py", "runner_unset")
    check("unset: CONTENT, DRIVE_ROOT, PACKAGE_DRIVE, PROJECT_LOCAL, RUNS_LOCAL are the old literals",
          (str(colab.CONTENT), str(colab.DRIVE_ROOT), str(colab.PACKAGE_DRIVE), str(colab.PROJECT_LOCAL), str(colab.RUNS_LOCAL))
          == ("/content", "/content/drive/MyDrive/OpenFOAM_Blood",
              "/content/drive/MyDrive/OpenFOAM_Blood/packages/AM2020_main_case_colab_package.zip",
              "/content/AM2020_main_case_package", "/content/am2020_main_case_runs"))
    check("unset: the build key has no solver_so_sha256",
          colab.checkpoint_build_key({"source": "zip", "package_sha256": "p"}) == {"source": "zip", "package_sha256": "p"})
    os.environ["AM2020_CONTENT_ROOT"] = "relative/dir"
    try:
        load(SRC / "run_main_case_colab.py", "runner_rel")
        check("a relative AM2020_CONTENT_ROOT is refused", False, "imported")
    except RuntimeError as error:
        check("a relative AM2020_CONTENT_ROOT is refused", "absolute" in str(error), str(error))
    os.environ.pop("AM2020_CONTENT_ROOT")

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        with zipfile.ZipFile(tmp / "pkg.zip", "w") as z:
            z.writestr(BOOT, FAKE_BOOT)
            z.writestr("cases/AM2020_straight_tube_growth_mechanics_smoke/README", "x\n")
            z.writestr("cases/AM2020_planar_mural_detachment/constant/mainCaseControls.json", '{"children": []}\n')
        of = tmp / "OpenFOAM-13"
        (of / "etc").mkdir(parents=True)
        (of / "etc" / "bashrc").write_text("# fake\n")
        (of / "platforms" / "linux64GccDPInt32Opt" / "bin").mkdir(parents=True)
        (of / "platforms" / "linux64GccDPInt32Opt" / "bin" / "foamRun").write_text("")
        lib = tmp / "lib" / "abc123"
        lib.mkdir(parents=True)
        so = lib / "libphaseClotAxisymmetricFluid.so"
        so.write_bytes(b"\x7fELF fake solver")
        (lib / "log.Allwmake").write_text("wmake libso .\n    ld: libphaseClotAxisymmetricFluid.so\n")
        sha = hashlib.sha256(so.read_bytes()).hexdigest()

        def roots(tag):
            return {"AM2020_CONTENT_ROOT": str(tmp / tag / "content"), "AM2020_RESULTS_ROOT": str(tmp / tag / "results")}

        def pre(tag, **over):
            env = {**roots(tag), "AM2020_OPENFOAM_DIR": str(of), "AM2020_SOLVER_SO": str(so),
                   "AM2020_SOLVER_SO_SHA256": sha, "AM2020_SIF_SHA256": "f" * 64}
            env.update(over)
            return {k: v for k, v in env.items() if v is not None}

        # Colab branch with only the two roots moved: ensure_openfoam + Allwmake, as before.
        r = run_main(tmp, "colab", roots("colab"), {})
        check("roots set: every derived path follows", str(r["runner"].RUNS_LOCAL).startswith(str(tmp / "colab" / "content"))
              and str(r["runner"].DRIVE_ROOT) == str(tmp / "colab" / "results"))
        check("no OpenFOAM dir: ensure_openfoam once, Allwmake once, no ldd",
              len(r["ensure"]) == 1 and len(r["allwmake"]) == 1 and not any("ldd -r" in c for _k, c in r["calls"]), str(r["calls"]))
        check("no OpenFOAM dir: environment.json has no cluster block", r["environment"] is not None and "cluster" not in r["environment"])
        check("no OpenFOAM dir: build key unchanged", r["runner"].checkpoint_build_key(r["result"]) ==
              {"source": "zip", "package_sha256": r["result"]["package_sha256"]})
        check("no OpenFOAM dir: the run reached the children", "children not run" in r["result"].get("error", ""), r["result"].get("error"))

        # Prebuilt mode, good.
        r = run_main(tmp, "good", pre("good"), {})
        check("prebuilt: ensure_openfoam never called", r["ensure"] == [])
        check("prebuilt: Allwmake never called", r["allwmake"] == [], str(r["allwmake"]))
        check("prebuilt: reached the children", "children not run" in r["result"].get("error", ""), r["result"].get("error"))
        check("prebuilt: the .so is in FOAM_USER_LIBBIN",
              (tmp / "good" / "home" / "libbin" / so.name).read_bytes() == so.read_bytes())
        check("prebuilt: log.Allwmake = build log + ldd transcript",
              r["log"] is not None and "wmake libso" in r["log"] and "libfiniteVolume.so =>" in r["log"], str(r["log"]))
        assess = load(SRC / "assess_case.py", "assess_new")
        check("prebuilt: assess COMPILE_FAILURE does not match log.Allwmake (library_compiled True)",
              bool(r["log"]) and not assess.COMPILE_FAILURE.search(r["log"]))
        check("prebuilt: build key carries solver_so_sha256",
              r["runner"].checkpoint_build_key(r["result"]).get("solver_so_sha256") == sha)
        c = (r["environment"] or {}).get("cluster", {})
        check("prebuilt: environment.json cluster block", c.get("sif_sha256") == "f" * 64 and c.get("solver_so_sha256") == sha
              and "node" in c and "slurm_job_id" in c and "slurm_job_partition" in c, str(c))

        # Refusals: each must stop before any Allwmake and before the children.
        def refused(tag, env, fake, want, extra=(), patch=None):
            r = run_main(tmp, tag, env, fake, extra, patch)
            err = r["result"].get("error", "")
            check(f"refused: {tag}", want in err and r["allwmake"] == [] and "children not run" not in err, err)
            return r
        refused("wrong_sha", pre("wrong_sha", AM2020_SOLVER_SO_SHA256="0" * 64), {}, "has sha256")
        stale = tmp / "stale" / "home" / "libbin"
        stale.mkdir(parents=True)
        (stale / "libold.so").write_text("old")
        refused("stale_libbin", pre("stale"), {"FAKE_LIBBIN": str(stale)}, "is not empty")
        r = refused("undefined_symbol", pre("undef"), {"FAKE_LDD": GOOD_LDD + "undefined symbol: _ZN4Foam3fooEv\t(./lib.so)\n"},
                    "ldd -r load test failed")
        check("undefined symbol: verdict COMPILE_FAILED and LOAD_TEST_FAILED in log.Allwmake",
              r["result"].get("verdict") == "COMPILE_FAILED" and "LOAD_TEST_FAILED" in (r["log"] or ""))
        refused("missing_library", pre("missing"), {"FAKE_LDD": GOOD_LDD + "\tlibumfpack.so.6 => not found\n"}, "ldd -r load test failed")
        r = refused("ldd_exit_nonzero", pre("lddrc"), {"FAKE_LDD_RC": "1"}, "ldd -r load test failed")   # clean transcript, exit 1
        check("ldd exit 1: LOAD_TEST_FAILED and the exit in log.Allwmake", "LOAD_TEST_FAILED" in (r["log"] or "") and "(exit 1)" in (r["log"] or ""))

        def corrupt_copy(runner):      # the copy into FOAM_USER_LIBBIN gains a byte: install_prebuilt_solver's re-check must refuse it
            class Sh:
                def __getattr__(self, n):
                    return getattr(shutil, n)

                def copyfile(self, a, b):
                    shutil.copyfile(a, b)
                    if Path(b).name == so.name:
                        with open(b, "ab") as f:
                            f.write(b"x")
                    return b
            runner.shutil = Sh()
        refused("copy_sha_mismatch", pre("copysha"), {}, "does not match sha256", patch=corrupt_copy)
        refused("wrong_commit", pre("commit"), {"FAKE_COMMIT": "0" * 40}, "is at")
        refused("so_without_sha", pre("nosha", AM2020_SOLVER_SO_SHA256=None), {}, "together or not at all")
        refused("so_without_openfoam_dir", pre("noof", AM2020_OPENFOAM_DIR=None), {}, "needs AM2020_OPENFOAM_DIR")
        nofoam = tmp / "of_bashrc_only"            # etc/bashrc, no platforms/*/bin/foamRun
        (nofoam / "etc").mkdir(parents=True)
        (nofoam / "etc" / "bashrc").write_text("# fake\n")
        nobashrc = tmp / "of_foamRun_only"         # platforms/*/bin/foamRun, no etc/bashrc
        (nobashrc / "platforms" / "linux64GccDPInt32Opt" / "bin").mkdir(parents=True)
        (nobashrc / "platforms" / "linux64GccDPInt32Opt" / "bin" / "foamRun").write_text("")
        refused("bashrc_but_no_foamRun", pre("nofoam", AM2020_OPENFOAM_DIR=str(nofoam)), {}, "has no etc/bashrc or platforms/*/bin/foamRun")
        refused("foamRun_but_no_bashrc", pre("nobashrc", AM2020_OPENFOAM_DIR=str(nobashrc)), {}, "has no etc/bashrc or platforms/*/bin/foamRun")
        refused("reference_library", pre("ref"), {}, "reference libraries", extra=("--p2prime-solver", str(tmp)))

        # Stop readers.
        body = "Time = 0.0030s\n\nPHASE_CLOT_DT a=1\n"
        logs = {"clock": body + CLOCK + "Time = 0.0031s\n\nEnd\n", "signal": body + SIGNAL + "Time = 0.0031s\n\nEnd\n",
                "signal_midline": body[:-1] + SIGNAL + "Time = 0.0031s\n\nEnd\n", "neither": body + "Time = 0.0031s\n\nEnd\n"}
        rd = load(SRC / "restart_driver.py", "rd_new")
        new = {"runner": colab.stopped_on_clock, "assess": lambda p: assess.s16_report(p.read_text())["wall_budget_stop"],
               "restart_driver": lambda p: rd.clock_stop_evidence(p.read_bytes())}
        for k, text in logs.items():
            (tmp / f"log.{k}").write_text(text)
        for reader, fn in new.items():
            got = {k: fn(tmp / f"log.{k}") for k in logs}
            if reader == "restart_driver":
                check("restart_driver: signal line accepted with exactly one step after it",
                      all(got[k]["stop_line"] and got[k]["steps_after_stop"] == 1 and got[k]["last_time"] == 0.0031
                          for k in ("signal", "signal_midline")), str(got))
                check("restart_driver: a log with neither line is not a stop", got["neither"]["stop_line"] is False)
            else:
                check(f"{reader}: signal line accepted (also inside another line)", got["signal"] is True and got["signal_midline"] is True, str(got))
                check(f"{reader}: a log with neither line is not a stop", got["neither"] is False, str(got))
        # The clock line: the values the pre-change sources (archive sapelo2_build_20261211) gave on these two logs, fixed here
        # so the check reads no archive. assess: its three wall-budget keys (the rest of s16_report reads other records).
        want = {"runner": {"clock": True, "neither": False},
                "assess": {"clock": (True, 0.0031, "truncated after 2.5 ms: gates scored to the truncation time, G9 NOT-EVALUABLE"),
                           "neither": (False, None, None)},
                "restart_driver": {"clock": {"stop_line": True, "steps_after_stop": 1, "last_time": 0.0031, "tail_bytes": 115},
                                   "neither": {"stop_line": False, "steps_after_stop": 0, "last_time": None, "tail_bytes": 54}}}
        wb = ("wall_budget_stop", "wall_budget_stop_time_s", "wall_budget_verdict")
        fixed = {**new, "assess": lambda p: tuple(assess.s16_report(p.read_text())[k] for k in wb)}
        for reader, exp in want.items():
            got = {k: fixed[reader](tmp / f"log.{k}") for k in exp}
            check(f"{reader}: clock and neither logs read exactly as before the change", got == exp, str(got))

    print(f"\n{len(FAILS)} failure(s)" + (": " + ", ".join(FAILS) if FAILS else ""))
    return 1 if FAILS else 0


if __name__ == "__main__":
    raise SystemExit(main())
