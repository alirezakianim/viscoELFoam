#!/usr/bin/env python3
"""EXECUTE cell 2 of the main-case notebook, from its first line, for EVERY launch of every pending batch that has a LAUNCHES entry, with the runner replaced by a stub (OI-142; docket
20261125-0435-release-time, report 16 and design rev. 1a). No network, no OpenFOAM, no Colab.

Why: release 93bfa33a stopped BATCH 96 launch 1 (retired since) with a NameError at the top of the cell; the selector (check_notebook_batch_selector.py) executes only the launch_plan block, the order check only
reads names. Nothing ran the cell the way Colab runs it. This does, per launch:
  * the repo-form export of the manifest (the repo's own tools/sync_from_workspace.py --export-repo-form, the tree a GitHub clone holds) is committed in a local clone of the repo (so the
    reference-library tags of REFERENCE_LIBRARY_BY_BATCH exist) and tagged; the cell's REPO_URL / EXPECTED_TAG / EXPECTED_REPO_DIGEST point at it (the digest is the notebook's own repo_digest over
    the export: the build re-pins the same three values after the dry run) and CONTENT at a scratch directory; BATCH, LAUNCH and RESTART_FROM are set from the notebook's own tables;
  * the cell then clones, verifies the digest, builds the package, extracts the runner from it, plans the launch and reaches `subprocess.Popen(runner_argv(...))`, replaced by a stub that records
    the argv and writes one planted log and run-exit-code.txt per child of --only;
  * a launch PASSES when the cell finishes, the stub ran exactly once, --only is the LAUNCHES entry, --seed-from is present exactly for a SEED_LAUNCHES launch (the seeded cold start of a chain: SEED_FROM
    is set to a fake tarball path), --restart-from is present exactly for a PROBE_RUNS launch, and the reference library flag is present exactly where REFERENCE_LIBRARY_BY_LAUNCH says so.
A patch that matches nothing is an error (never a silently inert stub).

  python3 -B scripts/check_notebook_launch_cell.py [--notebook NB] [--repo R] [--repo-form DIR] [--keep]    exit 0 = every launch passes, 1 = a launch fails, 2 = environment error
  python3 -B scripts/check_notebook_launch_cell.py --self-test      a read of BATCH planted above `BATCH = n` -> the launch FAILS (NameError); a seeded launch run with no SEED_FROM -> the cell refuses;
                                                                     a cell that stops appending --seed-from -> the guard FAILS the launch; a notebook whose Popen line no longer matches -> refused;
                                                                     and the live seeded batch's launches and BATCH 93 launch 1 PASS
"""
from __future__ import annotations

import argparse
import contextlib
import importlib.util
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import active_set  # noqa: E402
import check_notebook_cell_order as cell_order  # noqa: E402

NOTEBOOK = ROOT / active_set.NOTEBOOK
PLANT_SEEDED = (93, (1,))      # the cold launch the self-test seeds when the notebook has no SEEDED launch pending
SAPELO2_REFUSAL = "if BATCH in SAPELO2_ONLY_BATCHES:\n    raise SystemExit("      # the cell's refusal of a Sapelo2-only batch (BATCH 111 at 166 h; docket 20261211-0956-sapelo2-setup D6)
SEED_ASSEMBLY = "(['--seed-from', SEED_FROM] if SEED_FROM else [])"      # how the cell appends the flag after launch_plan
FAKE_SEED_NAME = "20261112-121136-am2020-main-case/case-after-run-FAKE-GATE.tar.gz"      # the old gate tarball of a seeded chain's session 1 (a path on Drive; the stub runner never opens it)
POPEN = "process = subprocess.Popen(runner_argv(runner, run_id, runner_args, ONLY), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)"
GIT = ["git", "-c", "user.name=launch-cell-guard", "-c", "user.email=guard@localhost", "-c", "commit.gpgsign=false", "-c", "core.hooksPath=/dev/null"]


class EnvError(Exception):
    pass


def repo_digest_function(src: str):
    """The notebook's own repo_digest (its marked block, executed): the same function the build pins with and the cell verifies with."""
    m = re.search(r"^# >>> repo_digest\n.*?^# <<< repo_digest\n", src, re.M | re.S)
    if m is None:
        raise EnvError("the cell holds no '# >>> repo_digest' ... '# <<< repo_digest' block")
    ns: dict = {}
    exec(compile(m.group(0), "repo_digest", "exec"), ns)
    return ns["repo_digest"]


def cell2_source(nb_path: Path) -> str:
    cells = [("".join(c["source"])) for c in json.loads(nb_path.read_text())["cells"] if c["cell_type"] == "code"]
    hits = [s for s in cells if "# >>> launch_plan" in s]
    if len(hits) != 1:
        raise EnvError(f"{nb_path}: {len(hits)} code cells hold the launch_plan block, wanted 1")
    return hits[0]


def sub1(src: str, pattern: str, repl: str, what: str) -> str:
    out, n = re.subn(pattern, lambda _m: repl, src, flags=re.M)
    if n != 1:
        raise EnvError(f"the cell holds {n} matches of {what} ({pattern}), wanted 1: the guard's patch would be silently inert")
    return out


def planted_log() -> str:
    """The one-line solver log the stub runner writes per child (the real runner is stubbed; nothing here is a solver result)."""
    return "stub runner: no solver ran\n"


def stub_source(content: Path, planted: Path) -> str:
    return f'''
class _FakeProc:
    def __init__(self, argv, **kw):
        _STUB_ARGV.append(list(argv)); self.stdout = iter(['(stub runner: no solver)\\n'])
        rid = argv[argv.index('--run-id') + 1]
        for c in (argv[argv.index('--only') + 1].split() if '--only' in argv else []):
            d = CONTENT / 'drive/MyDrive/OpenFOAM_Blood/runs' / rid / 'case-after-run-AM2020_planar_mural_detachment/runs' / c
            d.mkdir(parents=True, exist_ok=True)
            (d / 'log.phaseClotAxisymmetricFluid').write_text(open({str(planted)!r}).read())
            (d / 'run-exit-code.txt').write_text('0\\n')
    def wait(self): return 0
'''


def patch(src: str, content: Path, planted: Path, repo_url: str, tag: str, digest: str, batch: int, launch: int, restart: str, seed: str = "") -> str:
    src = sub1(src, r"^CONTENT = Path\('/content'\)$", f"CONTENT = Path({str(content)!r})", "CONTENT")
    src = sub1(src, r"^REPO_URL = '[^']*'$", f"REPO_URL = {repo_url!r}", "REPO_URL")
    src = sub1(src, r"^EXPECTED_REPO_DIGEST = '[0-9a-f]{64}'$", f"EXPECTED_REPO_DIGEST = {digest!r}", "EXPECTED_REPO_DIGEST")
    src = sub1(src, r"^EXPECTED_TAG = 'digest-[0-9a-f]{12}'$", f"EXPECTED_TAG = {tag!r}", "EXPECTED_TAG")
    src = sub1(src, r"^BATCH = \d+$", f"BATCH = {batch}", "BATCH")
    src = sub1(src, r"^LAUNCH = \d+$", f"LAUNCH = {launch}", "LAUNCH")
    src = sub1(src, r"^RESTART_FROM = ''$", f"RESTART_FROM = {restart!r}", "RESTART_FROM")
    src = sub1(src, r"^SEED_FROM = ''$", f"SEED_FROM = {seed!r}", "SEED_FROM")
    if src.count(POPEN) != 1:
        raise EnvError("the cell no longer holds the Popen line the stub replaces exactly once: update POPEN in this guard")
    return src.replace(POPEN, stub_source(content, planted) + "process = _FakeProc(runner_argv(runner, run_id, runner_args, ONLY))")


def run_cell(src: str, content: Path):
    """Execute the patched cell from its first line -> (error text or None, stub argv list, captured stdout)."""
    content.mkdir(parents=True, exist_ok=True)
    g = {"__name__": "__main__", "_STUB_ARGV": []}
    buf = io.StringIO()
    err = None
    saved = os.environ.get("AM2020_CONCURRENCY")
    try:
        with contextlib.redirect_stdout(buf):
            exec(compile(src, "cell2", "exec"), g)
    except BaseException as e:      # SystemExit included: the cell's refusals are SystemExit
        fr = [f for f in traceback.extract_tb(e.__traceback__) if f.filename == "cell2"]
        at = f" at cell-2 line {fr[-1].lineno}: {src.splitlines()[fr[-1].lineno - 1].strip()[:140]}" if fr else ""
        err = f"{type(e).__name__}: {str(e)[:300]}{at}"
    finally:
        if saved is None:
            os.environ.pop("AM2020_CONCURRENCY", None)
        else:
            os.environ["AM2020_CONCURRENCY"] = saved
    return err, g["_STUB_ARGV"], buf.getvalue()


def make_remote(repo: Path, tree: Path, td: Path) -> tuple[str, str, str]:
    """A clone of the real repo (its tags are the reference libraries') with the export copied over it, committed and tagged -> (file URL, tag, digest)."""
    manifest = (repo / "tools" / "manifest.txt").read_text()      # the export holds the manifest's files, not the manifest itself (the build reads it from the repo too)
    digest = repo_digest_function(cell2_source(NOTEBOOK))(tree, manifest)
    tag = "digest-" + digest[:12]
    remote = td / "remote"
    for cmd in (["git", "clone", "--quiet", str(repo), str(remote)],):
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            raise EnvError(f"{' '.join(cmd)}: {r.stderr.strip()[:300]}")
    shutil.copytree(tree, remote, symlinks=True, dirs_exist_ok=True)      # over the repo's own tools/manifest.txt and README: every manifest file is replaced, nothing else touched
    (remote / "tools" / "manifest.txt").write_text(manifest)      # the clone holds the COMMITTED manifest; the digest above is over the working copy's, which the sync commits (18c: an unsynced manifest edit gave "WRONG REPO CONTENT")
    for cmd in (GIT + ["-C", str(remote), "add", "-A"], GIT + ["-C", str(remote), "commit", "--quiet", "-m", "repo-form export of the workspace", "--allow-empty"], GIT + ["-C", str(remote), "tag", "-f", tag]):
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            raise EnvError(f"{' '.join(cmd[len(GIT):])}: {r.stderr.strip()[:300]}")
    return "file://" + str(remote), tag, digest


def export_repo_form(repo: Path, td: Path) -> Path:
    tool = repo / "tools" / "sync_from_workspace.py"
    if not tool.is_file() or not (repo / "tools" / "manifest.txt").is_file():
        raise EnvError(f"no repo clone with tools/sync_from_workspace.py and tools/manifest.txt at {repo} (set OFB_REPO)")
    tree = td / "tree"
    r = subprocess.run([sys.executable, "-B", str(tool), "--workspace", str(ROOT), "--export-repo-form", str(tree)], capture_output=True, text=True)
    if r.returncode:
        raise EnvError(f"sync_from_workspace --export-repo-form exit {r.returncode}: {(r.stdout + r.stderr).strip()[-300:]}")
    return tree


def expected(ns: dict, batch: int, launch: int):
    return ns["LAUNCHES"][batch][launch][0]


def judge(ns: dict, batch: int, launch: int, err, argvs, restart: str, seed: str) -> list[str]:
    bad = []
    if batch in ns.get("SAPELO2_ONLY_BATCHES", {}):      # a Sapelo2-only batch PASSES only when the cell stops at its refusal and the runner never starts
        return [] if err and "SAPELO2-ONLY" in err and not argvs else [f"BATCH {batch} is SAPELO2_ONLY_BATCHES: the cell must STOP with its SAPELO2-ONLY refusal before the runner; got error {err!r}, {len(argvs)} runner start(s)"]
    if err:
        return [f"cell 2 STOPPED: {err}"]
    if len(argvs) != 1:
        return [f"the stub runner ran {len(argvs)} times, wanted 1"]
    argv = argvs[0]
    only = argv[argv.index("--only") + 1] if "--only" in argv else None
    want = expected(ns, batch, launch)
    if only != want:
        bad.append(f"--only is {only!r}, wanted {want!r}")
    if ("--restart-from" in argv) != bool(restart):
        bad.append(f"--restart-from {'present' if '--restart-from' in argv else 'absent'}, wanted {'present' if restart else 'absent'}")
    if ("--seed-from" in argv) != bool(seed):
        bad.append(f"--seed-from {'present' if '--seed-from' in argv else 'absent'}, wanted {'present' if seed else 'absent'}")
    elif seed and argv[argv.index("--seed-from") + 1] != seed:
        bad.append(f"--seed-from {argv[argv.index('--seed-from') + 1]!r}, wanted {seed!r}")
    lib = ns.get("REFERENCE_LIBRARY_BY_BATCH", {}).get(batch)
    want_lib = bool(lib) and bool(ns.get("REFERENCE_LIBRARY_BY_LAUNCH", {}).get((batch, launch)))
    if lib and (lib[3] in argv) != want_lib:
        bad.append(f"the reference library flag {lib[3]} is {'present' if lib[3] in argv else 'absent'}, wanted {'present' if want_lib else 'absent'}")
    return bad


def run_batch(ns, src_cell, batch, launches, env, td, planted, seed_override=None, restart_override=None):
    """Every launch of `batch` -> [(batch, launch, [problems], only)]; the launches share one content directory. A launch of SEED_LAUNCHES gets SEED_FROM = a fake gate tarball (seed_override replaces it)."""
    out = []
    content = td / f"content_b{batch}"
    for launch in launches:
        pr = ns.get("PROBE_RUNS", {}).get((batch, launch))
        restart = (f"{content}/prev/case-after-run-{pr[2]}.tar.gz" if pr else "") if restart_override is None else restart_override
        seed = (f"{content}/prev/{FAKE_SEED_NAME}" if launch in ns.get("SEED_LAUNCHES", {}).get(batch, ()) else "") if seed_override is None else seed_override
        src = patch(src_cell, content, planted, env["url"], env["tag"], env["digest"], batch, launch, restart, seed)
        err, argvs, _stdout = run_cell(src, content)
        out.append((batch, launch, judge(ns, batch, launch, err, argvs, restart, seed), argvs[0][argvs[0].index("--only") + 1] if argvs and "--only" in argvs[0] else None))
    return out


def prepare(repo: Path, repo_form, td: Path):
    if shutil.which("git") is None:
        raise EnvError("git is not on PATH")
    if not (repo / ".git").exists():
        raise EnvError(f"{repo} is not a git clone")
    tree = Path(repo_form) if repo_form else export_repo_form(repo, td)
    url, tag, digest = make_remote(repo, tree, td)
    return {"url": url, "tag": tag, "digest": digest}


def live(nb: Path, repo: Path, repo_form, keep: bool) -> int:
    ns = active_set.compute(ROOT)["ns"]
    pending = [int(ns["BATCH"]), *[int(b) for b in ns.get("STAGED_BATCHES", ())], *[int(b) for b in ns.get("HOLD_BATCHES", {})]]
    pending = [b for b in dict.fromkeys(pending) if b in ns.get("LAUNCHES", {})]
    td = Path(tempfile.mkdtemp(prefix="ofb_launch_cell_"))
    try:
        env = prepare(repo, repo_form, td)
        src_cell = cell2_source(nb)
        planted = td / "planted_solver.log"
        planted.write_text(planted_log())
        rows = []
        for b in pending:
            rows += run_batch(ns, src_cell, b, sorted(ns["LAUNCHES"][b]), env, td, planted)
    finally:
        if not keep:
            shutil.rmtree(td, ignore_errors=True)
    for b, l, bad, only in rows:
        print(f"{'FAIL' if bad else 'PASS'} BATCH {b} launch {l}: cell 2 executed from its first line, runner stubbed, --only {only!r}" + "".join(f"\n     {x}" for x in bad))
    nbad = sum(1 for r in rows if r[2])
    print(f"notebook launch cell: {len(rows)} launch(es) of pending batches {pending} executed, {nbad} failed (tag {env['tag']}, repo digest {env['digest'][:12]})")
    return 1 if nbad else 0


def self_test(repo: Path) -> int:
    ns = active_set.compute(ROOT)["ns"]
    td = Path(tempfile.mkdtemp(prefix="ofb_launch_cell_st_"))
    ok = True

    def expect(what, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(("PASS " if good else "FAIL ") + what + (f": {detail}" if detail and not good else ""))

    try:
        env = prepare(repo, None, td)
        cell = cell2_source(NOTEBOOK)
        planted = td / "planted_solver.log"
        planted.write_text(planted_log())
        seeded = {b: sorted(l) for b, l in ns["SEED_LAUNCHES"].items()}      # a pending seeded batch comes from the notebook: a literal here went stale when its batch retired
        # shortcut: the seeded path runs on ONE pending seeded batch, the oldest (BATCH 105 beside 106 since the S46 build); the others' launch_plan refusals are check_notebook_batch_selector's negatives, and
        # the clause mutants below anchor on the oldest one's text, so they stop this test (count != 1) when it retires: re-pin them then
        seeded = dict([min(seeded.items())]) if seeded else {}
        ns_s, cell_s = ns, cell
        if not seeded:      # none live: the seeded path of the cell still ships, so PLANT one on a cold launch (93/1) in the cell source and the judge's tables; the checks below then read it exactly as for a real one
            seeded = {PLANT_SEEDED[0]: list(PLANT_SEEDED[1])}
            ns_s = {**ns, "SEED_LAUNCHES": {PLANT_SEEDED[0]: tuple(PLANT_SEEDED[1])}}
            cell_s = sub1(cell, r"^SEED_LAUNCHES = \{\}$", f"SEED_LAUNCHES = {{{PLANT_SEEDED[0]}: {tuple(PLANT_SEEDED[1])!r}}}", "SEED_LAUNCHES")
            print(f"NOTE no seeded batch is pending: the seeded checks run on a PLANTED seeded launch BATCH {PLANT_SEEDED[0]} launch {PLANT_SEEDED[1][0]}")
        (SB, SL), = seeded.items()
        real = ns_s is ns
        if SB in ns.get("SAPELO2_ONLY_BATCHES", {}):      # the shipped cell refuses this batch on Colab: its seeded path is checked on the cell without that refusal, the refusal itself just below
            assert cell_s.count(SAPELO2_REFUSAL) == 1, "self-test: the cell no longer holds the Sapelo2-only refusal once"
            unref, ns_u = cell_s.replace(SAPELO2_REFUSAL, "if False:\n    raise SystemExit("), {**ns_s, "SAPELO2_ONLY_BATCHES": {}}
            r = run_batch(ns, cell, SB, SL[:1], env, td, planted)[0]
            expect(f"BATCH {SB} launch {SL[0]} on the shipped cell: STOPS with the SAPELO2-ONLY refusal, the runner never starts", not r[2], str(r))
            r = run_batch(ns, unref, SB, SL[:1], env, td, planted)[0]
            expect(f"a cell without the Sapelo2-only refusal: BATCH {SB} launch {SL[0]} reaches the runner and FAILS (the negative can fail)", r[2] and "SAPELO2-ONLY refusal" in r[2][0], str(r))
            cell_s, ns_s = unref, ns_u
        pos = run_batch(ns_s, cell_s, SB, SL, env, td, planted)
        expect(f"BATCH {SB} launches {SL} (seeded: --seed-from present, no --restart-from) PASS", len(pos) == len(SL) and all(not r[2] for r in pos), str(pos))
        p93 = run_batch(ns, cell, 93, [1], env, td, planted)
        expect("BATCH 93 launch 1 PASSES", all(not r[2] for r in p93), str(p93))
        bad = cell_order.plant_oi142(cell_s)
        expect("the OI-142 plant changed the cell", bad != cell_s)
        r = run_batch(ns_s, bad, SB, SL[:1], env, td, planted)[0]
        expect("OI-142 planted above `BATCH = n`: launch 1 FAILS with the NameError", r[2] and "NameError" in r[2][0] and "BATCH" in r[2][0], str(r))
        if real:      # a real seeded batch: launch_plan's own branch refuses it with no SEED_FROM
            r = run_batch(ns_s, cell_s, SB, SL[:1], env, td, planted, seed_override="")[0]
            expect(f"BATCH {SB} launch {SL[0]} with no SEED_FROM: the cell STOPS with launch_plan's refusal", r[2] and "SEED_FROM" in r[2][0] and "ValueError" in r[2][0], str(r))
        else:      # planted: the shipped rule is the generic one (a SEED_FROM on a launch SEED_LAUNCHES does not list is refused), run on the UNPLANTED cell
            r = run_batch(ns, cell, SB, SL[:1], env, td, planted, seed_override=f"{td}/prev/{FAKE_SEED_NAME}")[0]
            expect(f"BATCH {SB} launch {SL[0]} (not seeded in the notebook) with a SEED_FROM set: the cell STOPS with launch_plan's refusal", r[2] and "SEED_FROM is read only by a SEEDED launch" in r[2][0] and "ValueError" in r[2][0], str(r))
        if real:      # BATCH 105's cold-start refusal has two halves a mutant could drop: RESTART_FROM set, and a SEED_FROM that is not the old gate's run (20261112-121136); each negative is run on the real cell and on a cell without that half (the negative must be able to fail)
            half = {"RESTART_FROM": ("restart_from or not seed_from or '20261112-121136'", "not seed_from or '20261112-121136'", dict(restart_override=f"{td}/prev/case-after-run-20261202-044825.tar.gz")),
                    "the seed run id": ("or '20261112-121136' not in str(seed_from)", "", dict(seed_override=f"{td}/prev/20261202-044825-am2020-main-case/case-after-run-W86_CA.tar.gz"))}
            for name, (drop, keep, kw) in half.items():
                refused = lambda r: bool(r[2]) and "SEEDED COLD start" in r[2][0] and "ValueError" in r[2][0]
                r = run_batch(ns_s, cell_s, SB, SL[:1], env, td, planted, **kw)[0]
                expect(f"BATCH {SB} launch {SL[0]} with a cold-start input that breaks {name}: the cell STOPS with the SEEDED COLD start refusal", refused(r), str(r))
                # the clause is read in the seeded batch's OWN branch: a later branch (the retired 109/110 text still in the cell) carries the same words
                m_branch = re.search(rf"^    if batch (?:==|in) \(?[\d, ]*\b{SB}\b[\d, ]*\)?:$", cell_s, re.M)
                assert m_branch, f"self-test: the cell has no `if batch == {SB}:` branch"
                b_start = m_branch.start()
                b_end = (lambda e: e.start() if e else len(cell_s))(re.compile(r"^    if batch ", re.M).search(cell_s, m_branch.end()))
                assert cell_s[b_start:b_end].count(drop) == 1, f"self-test: BATCH {SB}'s branch no longer holds the cold-start clause {drop!r} once"
                r = run_batch(ns_s, cell_s[:b_start] + cell_s[b_start:b_end].replace(drop, keep) + cell_s[b_end:], SB, SL[:1], env, td, planted, **kw)[0]
                expect(f"a cell without {name} in that refusal ACCEPTS the same launch (the negative can fail)", not refused(r), str(r))
        assert cell_s.count(SEED_ASSEMBLY) == 1, "self-test: the cell no longer appends --seed-from as SEED_ASSEMBLY, once"
        r = run_batch(ns_s, cell_s.replace(SEED_ASSEMBLY, "[]"), SB, SL[:1], env, td, planted)[0]
        expect("a cell that stops appending --seed-from: the launch FAILS (--seed-from absent)", r[2] and "--seed-from absent" in r[2][0], str(r))
        try:
            run_batch(ns_s, cell_s.replace(POPEN, "pass"), SB, SL[:1], env, td, planted)
            expect("a cell without the Popen line is refused by the guard", False, "no EnvError")
        except EnvError as e:
            expect("a cell without the Popen line is refused by the guard", "Popen" in str(e), str(e))
    except EnvError as e:
        print(f"ENVIRONMENT {e}")
        return 2
    finally:
        shutil.rmtree(td, ignore_errors=True)
    print("NOTEBOOK LAUNCH CELL SELF-TEST " + ("PASSED" if ok else "FAILED"))
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--notebook", type=Path, default=NOTEBOOK)
    ap.add_argument("--repo", type=Path, default=Path(os.environ.get("OFB_REPO") or ROOT.parent / "OpenFoam_blood_repo"))
    ap.add_argument("--repo-form", type=Path, default=None, help="an existing repo-form export (sync_from_workspace.py --export-repo-form) instead of making one")
    ap.add_argument("--keep", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    try:
        return self_test(a.repo) if a.self_test else live(a.notebook, a.repo, a.repo_form, a.keep)
    except EnvError as e:
        print(f"ENVIRONMENT {e}")
        return 2


if __name__ == "__main__":
    sys.exit(main())
