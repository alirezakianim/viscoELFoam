#!/usr/bin/env python3
"""The notebook must RUN the batch it was just built for.

WHY THIS EXISTS. build_main_case_colab_package.sh re-pins EXPECTED_SHA in the
notebook every time it builds, so the notebook always downloads the NEW
package -- and it has never touched `BATCH`, the variable that selects WHICH
CHILDREN to run. On 2026-09-08 that combination shipped: package 53c4edb6
carried three new children (em26_blend_off, em26_blend_on,
em26_transport_only) and the notebook was pinned to it correctly, while
`BATCH = 25` still selected em_2vel_carrier and em_2vel_carrier_ero. It would
have downloaded the right package and re-run the PREVIOUS batch, burning a
paid Colab session to reproduce a result already on disk. Alireza spotted it
by reading the notebook; nothing in the build would have.

Note that "do the named children exist?" would NOT have caught it -- the
Batch 25 children still exist and still generate. The failure is that the
selector points at an OLDER entry than the newest one defined. That is what
this checks.

LAUNCHES (2026-10-08, BATCH 72 split into two parallel Colab sessions). A batch with several launches is
only as safe as EACH launch's exact command. This also executes the notebook's `# >>> launch_plan`
block (the one implementation the cell itself calls) for every launch of the selected batch and of every
batch that clones a reference library, builds the argv the cell would hand Popen (the git clone is the
only thing stubbed), parses it with the runner's OWN argparse and runs the runner's OWN start-of-session
library check on it. It refuses: a launch that clones a library none of its children names (the runner
says "built for nothing"), a launch that omits the library a child names, launches that do not partition
the batch, the G23-0 identity pair split across launches, a default LAUNCH other than 1. `--self-test`
runs a mutated copy of the notebook through each of those and requires each to be refused for its stated
reason.

DELIBERATELY RE-RUNNING AN OLD BATCH is legitimate. This refuses it at BUILD
time only, because building a package is the act that says "there is
something new to run". Set BATCH to whatever you like to run an old batch by
hand; just do not ship a package whose notebook ignores it.
"""

from __future__ import annotations

import argparse
import ast
import contextlib
import io
import decimal
import json
import re
import sys
from pathlib import Path

NOTEBOOK = Path(__file__).resolve().parents[1] / (
    "notebooks/AM2020_main_case_colab.ipynb"
)
CONTROLS = Path(__file__).resolve().parents[1] / (
    "cases/AM2020_planar_mural_detachment/constant/mainCaseControls.json"
)


# The S26 release's identity (release-126d7e91, tag digest-63ebce1105e6; design 2026-10-18-S26.1 rev. 2.2 'The S3 control'): the s26 reference library (BATCH 85's, retired 2026-10-19: no live batch clones it now; the pin is kept). A FIXED release, so its digest is spelt here once, and the notebook's
# S26REF_* constants must equal it (a tag and digest changed together would still be a prefix-consistent pair of the WRONG release).
S26_RELEASE_REPO_DIGEST = "63ebce1105e65344d1cb586c9e494678c14776916bb10e2368795449ebe30271"
# The S36 release's identity (release-ee3551ab, tag digest-432d150d213f; S37 run 1, BATCH 95, DECISIONS D8.2): the shipped arm of every S37 control (B_FREE, B_FREE_3373, START_B) is
# this binary, built through the s36 reference library. A FIXED release, so its digest is spelt here once; the notebook's S36REF_* constants must equal it, and they must be spelt so
# that the release build's re-pin of EXPECTED_REPO_DIGEST / EXPECTED_TAG (scripts/build_main_case_colab_package.sh) can never move them onto the S37 release.
S36_RELEASE_REPO_DIGEST = "432d150d213ff5f7d1deb4cca922353a4b5461eb0d2463ba6191815bd5a33e44"
# The S37 reference release's identity (release-ce33af99, tag digest-2d2108224161; S40 gate G40-6, BATCH 98): the reference arm S40_REF_A / S40_REF_B is this binary, built through the s37 reference library. A FIXED release, so its digest is spelt here once;
# the notebook's S37REF_* constants must equal it, and they must be spelt so that the release build's re-pin of EXPECTED_REPO_DIGEST / EXPECTED_TAG (which moves to the S40 release) can never reach them.
S37_RELEASE_REPO_DIGEST = "2d2108224161f0a9febf5e5a084387c8edb7e8c5fc3e4aac3646d51673e70427"
S46_RELEASE_REPO_DIGEST = "9a1d7ed6d67e7ee791f0fda12f2bc2835376c29c51df6f49c31819d7a60acf31"      # release 8296be69 (BATCH 107 arms S47_GA and S47_GC; retired: the pin is kept)
S45_RELEASE_REPO_DIGEST = "41da4ec1d3581541208fa19030573ac537913ca1a9148e00a3655a700d5aef8f"      # release e8ed9d27 (BATCH 107 arm S47_G0; retired: the pin is kept)
S47_RELEASE_REPO_DIGEST = "798b493270953958453519002a7b287b74575a813238548e805a14586e8386b7"      # release 34e5121e (tag digest-798b49327095; BATCH 109 launch 1 arms S48_A0 and S48_B0P: the s47 library)
RUNNER = Path(__file__).resolve().parents[1] / (
    "cases/AM2020_planar_mural_detachment/scripts/run_main_case_colab.py"
)
ARCHIVE = Path(__file__).resolve().parents[1] / "cases/AM2020_planar_mural_detachment/archive/retiredChildren.json"
# SINCE THE ACTIVE-SET RETIREMENT (2026-11-25, design research/designs/2026-11-25-active-set-release.md) the pending batches were BATCH 97 (the smaller-clot series at the fork; retired 2026-11-26 with the S40 gate) and the HOLD 93; since 2026-11-26 they are BATCH 98 (the S40 digit gate G40-6) and the HOLD 93 (the round-vessel gate). Every other batch is RETIRED:
# its rows (BATCHES, LAUNCHES, REFERENCE_LIBRARY_*, PROBE_*, ONE_CORE_BATCHES, LAUNCH_CONCURRENCY, the narrative) are in ARCHIVE, key `batches`, and in no live table; the tables below describe what the live batches need.
# A table the live batches need nothing from is {} / () here, and the notebook has no such name (a missing name reads as empty): an entry in the notebook that this file does not hold is refused.
IDENTITY_PAIRS: dict = {}       # launches that must share one launch (bitwise-compared arms): none live
ONE_SESSION: dict = {}          # batches that are ONE session by decision: none live
# 1-core runtime batches with a decided session list (CONCURRENCY 1, ONE solver thread, NO MKL_CBWR pin; design 2026-10-10-S25 section 12.1): the children of each launch IN THE ORDER THEY RUN (the generator's matrix order;
# dry_run launch_filters_generate asserts the built order). BATCH 93: ONE cold launch of the steady child. BATCH 98: ONE launch of three children one after the other (S40_REF_A, S40_REF_B, S40_NEW; each a seeded cold start, no restart); the children are the controls' series y_mca lt children that carry a stop_after_step.
ONE_CORE_SESSIONS = {93: {1: ("AX_STEADY",)},
                     111: {2: ("W86_N1",)}}      # BATCH 111 (docket research/investigations/20261210-1008-he-three-outcomes, DESIGN section 4): ONE launch left (launch 2, W86_N1; the other nine returned and left on 2026-12-15, RETIRED_LAUNCHES), BATCH 109 and 110 returned and are retired (2026-12-10)
SESSION_SHARERS: dict = {}      # children that must run in the same cold launch: none live
ONE_CORE_ONE_SESSION = ()       # 1-core batches that are one session with no LAUNCHES entry: none live
ONE_CORE_LIBRARY_LAUNCHES = {93: {1: []}, 111: {2: []}}      # BATCH 109 launch 1 passes --s47-solver (S48_A0, S48_B0P: release 34e5121e); every other launch names no reference library
RESTART_LAUNCHES: dict = {}     # launches that ARE a restart of an earlier launch's child: none live (the notebook has no such table)
RETIRED_LAUNCHES: dict = {111: (1, 3, 4, 5, 6, 7, 8, 9, 10), 113: (2, 4, 5, 6, 7, 9, 10)}     # launch numbers that left a batch (or are RESERVED) and are never reused: BATCH 111's nine returned launches (2026-12-15); launch 2 (W86_N1) is its last; BATCH 113's seven returned or stopped launches (2026-12-16); 1, 3, 8 are left
# PROBE_LAUNCHES: the launches that RESTART another run's write from a tarball (RESTART_FROM required, naming the run of PROBE_RUNS; SEED_FROM refused): BATCH 109 launch 1, the S46 stage 2 cost gate (a restart of W86_M22's write 1034; BATCH 108, the S47 cores test, and BATCH 107, the digit gate, are retired). The notebook's table must equal this one; a table it gains or loses is refused.
PROBE_LAUNCHES: dict = {}      # BATCH 111's six continuations became t=0 seeded cold starts (docket 20261211-0956-sapelo2-setup D6), so no launch is a probe; BATCH 109 launch 1 (the S46 stage 2 cost gate): a restart of W86_M22's write 1034 (BATCH 108, the S47 cores test, is retired)
# STAGED batches: built into BATCHES but NOT selectable as the default (a package built from this notebook must not start them). The notebook's STAGED_BATCHES must be this tuple.
STAGED = (113, 114)      # BATCH 114 (S50 probe and cold matrix, D10; Sapelo2 only, nothing launches without Alireza); BATCH 113 (the BATCH 111 continuations and arm F, EXT-06; Sapelo2 only); BATCH 112 (OI-160 2h twins, docket 20261211-1750 build 09) returned and retired 2026-12-15; before: () -- BATCH 110 (S5-2) waits behind BATCH 109; release it by editing this tuple and the notebook's STAGED_BATCHES in one edit
RESTART_OPTIONAL: dict = {}         # chain launches (run once per session; session 1 is the seeded start, a later session restarts): none live (BATCH 98 is a cold start, a restart is refused)
SEED_LAUNCHES: dict = {111: (2,)}          # BATCH 111: launch 2 (W86_N1) at t=0 (D6 of docket 20261211-0956-sapelo2-setup); seeded cold starts (SEED_FROM = the old gate tarball): BATCH 109 launches 2 (S48_G4S), 3 (S48_G4C), 4 (S48_G4P) and 5 (S48_AR), BATCH 110 launch 1 (S5_2); launch_plan refuses a SEED_FROM for every other launch
# SAPELO2_ONLY: the batches the notebook refuses on Colab (SAPELO2_ONLY_BATCHES; their children's wall_budget_h exceeds one Colab VM: BATCH 111 at 166 h, create_cases.Y_WALL_BUDGET_MAX_H). The notebook's keys must equal this.
SAPELO2_ONLY = (111, 113, 114)      # 114: the S50 probe and cold matrix (D10); (112, the OI-160 2h twins, retired 2026-12-15); 113: the continuations and arm F (EXT-06)
AX_BATCH = 93          # the round vessel's geometry gate, release 1: ONE cold launch of the controls' ax_ret children (the steady child only), derived from the controls (check_ax_batch)
S40_GATE_BATCH = None   # BATCH 98 retired 2026-11-27 (S41 build); check_s40_gate returns at once (was 98)   # the S40 digit gate G40-6: ONE launch, three children one after the other (the series y_mca lt children with a stop_after_step), derived from the controls (check_s40_gate)
RESTART_ASSEMBLY = "(['--restart-from', RESTART_FROM] if RESTART_FROM else [])"      # how the notebook appends the flag after launch_plan; the restarted builds below mirror it
FAKE_RESTART = "/content/drive/MyDrive/launch1/20261202-044825-am2020-main-case/from-20261202-045706-20261202-215401-20261203-080956-20261207-051107-20261205-091942-20261205-091956/case-after-run-FAKE.tar.gz"      # a previous session's tarball (a restart; a cold launch must refuse it); it names the source run of BATCH 109's PROBE_RUNS row (20261202-215401, W86_M22), as launch_plan requires of a probe launch
FAKE_SEED = "/content/drive/MyDrive/launch1/20261112-121136-am2020-main-case/case-after-run-FAKE-GATE.tar.gz"      # a seeded start's --seed-from: the OLD gate tarball, whose run id is 20261112-121136 (a seed no launch takes now: a SEED_FROM is refused everywhere)
FAKE_SOLVER = "/content/openfoam-blood-ref/user-applications/phaseClotAxisymmetricFluid"
FAKE_BASE = ["--package", "/content/package.zip", "--repo-digest", "0" * 64]


class LaunchError(Exception):
    """A launch's command is one the runner (or the pre-registration) would refuse."""


def fail(message: str) -> None:
    print(f"notebook batch selector: {message}", file=sys.stderr)
    raise SystemExit(1)


def source_of(notebook: Path) -> str:
    nb = json.loads(notebook.read_text())
    return "\n".join("".join(c["source"]) for c in nb["cells"])


def parse(text: str) -> tuple[int, dict[int, str]]:
    selected = re.search(r"^BATCH = (\d+)\s*$", text, re.M)
    if not selected:
        fail("no `BATCH = <n>` line found; the selector may have been renamed")

    start = text.find("BATCHES = {")
    if start < 0:
        fail("no `BATCHES = {` mapping found")
    depth, end = 0, None
    for i in range(text.index("{", start), len(text)):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                end = i + 1
                break
    if end is None:
        fail("the BATCHES mapping is not brace-balanced")

    # Comment lines inside the mapping are stripped by ast; a trailing comma
    # and tuple values are both fine for literal_eval.
    mapping = ast.literal_eval(text[text.index("{", start):end])
    batches = {int(k): v[0] for k, v in mapping.items()}
    return int(selected.group(1)), batches



# ---- the launches ------------------------------------------------------------

def launch_cell(notebook: Path = NOTEBOOK) -> str:
    """The notebook code cell that holds the `# >>> launch_plan` block (other cells are not all Python)."""
    cells = ["".join(c["source"]) for c in json.loads(notebook.read_text())["cells"] if c["cell_type"] == "code"]
    hits = [c for c in cells if "# >>> launch_plan" in c]
    if len(hits) != 1:
        raise LaunchError(f"{len(hits)} notebook code cells carry `# >>> launch_plan`; exactly one must")
    return hits[0]


NAMES = ("P2PRIME_TAG", "P2PRIME_REPO_DIGEST", "S22REF_TAG", "S22REF_REPO_DIGEST", "BASELINE_TAG", "BASELINE_REPO_DIGEST", "S26REF_TAG", "S26REF_REPO_DIGEST", "S36REF_TAG", "S36REF_REPO_DIGEST", "S37REF_TAG", "S37REF_REPO_DIGEST", "S46REF_TAG", "S46REF_REPO_DIGEST", "S45REF_TAG", "S45REF_REPO_DIGEST", "S47REF_TAG", "S47REF_REPO_DIGEST", "BATCHES", "LAUNCHES", "LAUNCH", "SAPELO2_ONLY_BATCHES",
         "LAUNCH_CONCURRENCY", "CONCURRENCY", "REFERENCE_LIBRARY_BY_BATCH", "REFERENCE_LIBRARY_BY_LAUNCH",
         "ONE_CORE_BATCHES", "ONE_CORE_MKL_THREADS", "RESTART_FROM", "STAGED_BATCHES", "HOLD_BATCHES")


def notebook_names(cell: str) -> dict:
    """The cell's top-level literal assignments of NAMES, executed in order (nothing else runs)."""
    ns: dict = {}
    for node in ast.parse(cell).body:
        if (isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id in NAMES):
            exec(compile(ast.Module([node], []), "notebook", "exec"), ns)
    missing = [n for n in NAMES if n not in ns]
    if missing:
        raise LaunchError(f"the notebook cell has no top-level assignment of {missing}")
    return ns


def launch_functions(cell: str) -> dict:
    start, end = cell.find("# >>> launch_plan\n"), cell.find("# <<< launch_plan\n")
    if start < 0 or end < start or cell.count("# >>> launch_plan") != 1:
        raise LaunchError("the notebook cell has no single `# >>> launch_plan` ... `# <<< launch_plan` block")
    ns: dict = {}
    exec(compile(cell[start:end], "launch_plan", "exec"), ns)
    for name in ("launch_plan", "library_args", "runner_argv"):
        if name not in ns:
            raise LaunchError(f"the launch_plan block defines no {name}")
    return ns


_RUNNER_NS: dict = {}


def runner_namespace() -> dict:
    """The runner module executed from source (not as __main__)."""
    if not _RUNNER_NS:
        src = RUNNER.read_text()
        # the two lines of main() this check mirrors; if they move, this must be re-read
        for pin in ('reference_args = {"p2prime": args.p2prime_solver, "s22": args.s22_solver, "baseline": args.baseline_solver, "s26": args.s26_solver, "s36": args.s36_solver, "s37": args.s37_solver, "s46": args.s46_solver, "s45": args.s45_solver, "s47": args.s47_solver}',
                    "reference_libraries_needed(\n                series_filter,"):
            if src.count(pin) != 1:
                raise LaunchError(f"the runner no longer contains the pinned text {pin!r} once; re-read main()")
        _RUNNER_NS.update({"__name__": "runner_for_launch_check", "__file__": str(RUNNER)})
        exec(compile(src, str(RUNNER), "exec"), _RUNNER_NS)
    return _RUNNER_NS


class _Stop(Exception):
    pass


def runner_accepts(argv: list, controls: Path = CONTROLS) -> argparse.Namespace:
    """Parse argv (the Popen command) with the runner's own argparse, then run the runner's own
    start-of-session library check on it. Raises LaunchError with the runner's words if it refuses."""
    ns = runner_namespace()
    original = argparse.ArgumentParser.parse_args

    def stop(self, args=None, namespace=None):
        raise _Stop(original(self, args, namespace))
    saved = sys.argv
    argparse.ArgumentParser.parse_args = stop
    sys.argv = ["run_main_case_colab.py"] + list(argv[2:])
    usage = io.StringIO()
    try:
        with contextlib.redirect_stderr(usage):
            ns["main"]()
        raise LaunchError("the runner's main() returned before reading its arguments")
    except _Stop as parsed:
        args = parsed.args[0]
    except SystemExit as exc:
        raise LaunchError(f"the runner's argparse rejects the argv ({exc}): {usage.getvalue().strip().splitlines()[-1:]}")
    finally:
        argparse.ArgumentParser.parse_args = original
        sys.argv = saved
    needed = ns["reference_libraries_needed"](args.only.strip(), controls)
    try:
        ns["check_reference_libraries"](needed, {"p2prime": args.p2prime_solver, "s22": args.s22_solver, "baseline": args.baseline_solver, "s26": args.s26_solver, "s36": args.s36_solver, "s37": args.s37_solver, "s46": args.s46_solver, "s45": args.s45_solver, "s47": args.s47_solver})
    except RuntimeError as error:
        raise LaunchError(f"the runner would refuse this argv at the start of the session: {error}")
    return args


def check_launches(cell: str, controls: Path = CONTROLS, selected: int | None = None) -> list:
    """Every launch of the selected batch and of every batch that clones a reference library: its
    printed lines and its exact runner argv, accepted by the runner. Returns one record per launch."""
    names = notebook_names(cell)
    fn = launch_functions(cell)
    batches, launches = names["BATCHES"], names["LAUNCHES"]
    by_batch, by_launch = names["REFERENCE_LIBRARY_BY_BATCH"], names["REFERENCE_LIBRARY_BY_LAUNCH"]
    known = {c["child_id"] for c in json.loads(controls.read_text())["children"] if c.get("child_id")}
    if names["LAUNCH"] != 1:
        raise LaunchError(f"the default is LAUNCH = {names['LAUNCH']}; it must be LAUNCH = 1")
    if names["RESTART_FROM"] != "":
        raise LaunchError(f"RESTART_FROM is {names['RESTART_FROM']!r}; the shipped notebook must be a cold start (RESTART_FROM = ''), "
                          f"a restart names its tarball by hand for one session (S25 section 2C)")
    one_core = {"batches": names["ONE_CORE_BATCHES"], "threads": names["ONE_CORE_MKL_THREADS"]}
    if fn.get("RESTART_LAUNCHES", {}) != RESTART_LAUNCHES:
        raise LaunchError(f"the notebook's RESTART_LAUNCHES {fn.get('RESTART_LAUNCHES', {})!r} is not the selector's {RESTART_LAUNCHES!r}: a restart launch would be checked as a cold start (or the reverse)")
    if tuple(names["STAGED_BATCHES"]) != STAGED:
        raise LaunchError(f"the notebook's STAGED_BATCHES {tuple(names['STAGED_BATCHES'])!r} is not the selector's STAGED {STAGED!r}: a staged batch could be selected as the default, or an unstaged one held back")
    if fn.get("RESTART_OPTIONAL", {}) != RESTART_OPTIONAL:
        raise LaunchError(f"the notebook's RESTART_OPTIONAL {fn.get('RESTART_OPTIONAL', {})!r} is not the selector's {RESTART_OPTIONAL!r}: a chain launch would be refused a RESTART_FROM, or accept none")
    if fn.get("SEED_LAUNCHES", {}) != SEED_LAUNCHES:
        raise LaunchError(f"the notebook's SEED_LAUNCHES {fn.get('SEED_LAUNCHES', {})!r} is not the selector's {SEED_LAUNCHES!r}: a seeded start (MM_LT from the gate) would be run unseeded, or refused its seed")
    if tuple(sorted(names["SAPELO2_ONLY_BATCHES"])) != SAPELO2_ONLY or any(not str(v).strip() for v in names["SAPELO2_ONLY_BATCHES"].values()):
        raise LaunchError(f"the notebook's SAPELO2_ONLY_BATCHES {sorted(names['SAPELO2_ONLY_BATCHES'])!r} is not the selector's {SAPELO2_ONLY!r} (with a reason each): a Sapelo2-only batch (wall budget over one Colab VM) would be launched on Colab, or a Colab batch refused")
    if fn.get("PROBE_LAUNCHES", {}) != PROBE_LAUNCHES:
        raise LaunchError(f"the notebook's PROBE_LAUNCHES {fn.get('PROBE_LAUNCHES', {})!r} is not the selector's {PROBE_LAUNCHES!r}: a restart probe would be run cold, or a cold launch refused a RESTART_FROM")
    known_ids = known
    retired_nb = fn.get("RETIRED_BATCHES")
    if not ARCHIVE.is_file():
        raise LaunchError(f"{ARCHIVE} is absent: RETIRED_BATCHES names batches whose rows live there")
    arc_batches = json.loads(ARCHIVE.read_text()).get("batches", {})
    if not isinstance(retired_nb, dict) or sorted(retired_nb) != sorted(int(k) for k in arc_batches) or any(not str(r).strip() for r in retired_nb.values()):
        raise LaunchError(f"the notebook's RETIRED_BATCHES {sorted(retired_nb) if isinstance(retired_nb, dict) else retired_nb!r} is not the archive's batches {sorted(int(k) for k in arc_batches)!r} (with a reason each): "
                          f"a retired batch could be launched, or a live one refused")
    live_tables = (("BATCHES", batches), ("LAUNCHES", launches), ("REFERENCE_LIBRARY_BY_BATCH", by_batch), ("ONE_CORE_BATCHES", names["ONE_CORE_BATCHES"]), ("LAUNCH_CONCURRENCY", names["LAUNCH_CONCURRENCY"]),
                   ("REFERENCE_LIBRARY_BY_LAUNCH", [k[0] for k in by_launch]), ("PROBE_RUNS", [k[0] for k in fn.get("PROBE_RUNS", {})]), ("PROBE_LAUNCHES", fn.get("PROBE_LAUNCHES", {})),
                   ("RESTART_LAUNCHES", fn.get("RESTART_LAUNCHES", {})), ("RESTART_OPTIONAL", fn.get("RESTART_OPTIONAL", {})), ("SEED_LAUNCHES", fn.get("SEED_LAUNCHES", {})), ("LAUNCH_PAIRS", fn.get("LAUNCH_PAIRS", {})))
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import active_set      # a child of a retired batch may stay ONLY as a dependency of a pending batch (restart source, seed: design 11 section 2, report 12 C6)
    in_closure = set(active_set.compute()["active"])
    for _b in sorted(retired_nb):
        _live = [c for c in arc_batches[str(_b)].get("children", []) if c in known_ids and c not in in_closure]
        if _live:
            raise LaunchError(f"BATCH {_b} is RETIRED but {_live} are live children in the controls and no pending batch needs them: retire the batch's children, or take the batch out of the archive, not half")
        _where = [n for n, tbl in live_tables if _b in tbl]
        if _where or _b in ONE_CORE_SESSIONS or _b in ONE_SESSION:
            raise LaunchError(f"BATCH {_b} is RETIRED but is still in {_where + (['the selector ONE_CORE_SESSIONS / ONE_SESSION'] if _b in ONE_CORE_SESSIONS or _b in ONE_SESSION else [])}")
        try:
            fn["launch_plan"](_b, 1, batches, launches, by_batch, by_launch, 1, say=lambda _l: None, one_core=one_core, restart_from="")
        except ValueError as error:
            if "RETIRED" not in str(error):
                raise LaunchError(f"retired BATCH {_b}: launch_plan refused it for another reason ({error}); it must say RETIRED")
        except KeyError:
            raise LaunchError(f"retired BATCH {_b}: launch_plan did not refuse it with the word RETIRED (it looked the batch up and found no row)")
        else:
            raise LaunchError(f"retired BATCH {_b}: launch_plan did not refuse it (a retired batch would launch children the controls no longer have)")
    if cell.count(RESTART_ASSEMBLY) != 1:
        raise LaunchError(f"the notebook no longer appends the restart flag as {RESTART_ASSEMBLY!r} exactly once; the restarted builds of the chain launches mirror that line and must be re-read")
    # the baseline release's pin (BATCH 76 launch 1): its own constants, spelt so the release re-pin never touches them
    if not re.fullmatch(r"[0-9a-f]{64}", names["BASELINE_REPO_DIGEST"]) or names["BASELINE_TAG"] != "digest-" + names["BASELINE_REPO_DIGEST"][:12]:
        raise LaunchError(f"BASELINE_TAG {names['BASELINE_TAG']!r} is not 'digest-' + the first 12 hex of BASELINE_REPO_DIGEST {names['BASELINE_REPO_DIGEST']!r}")
    for _b in (76, 78):
        if _b in by_batch and tuple(by_batch[_b][:3]) != ("baseline", names["BASELINE_TAG"], names["BASELINE_REPO_DIGEST"]):
            raise LaunchError(f"REFERENCE_LIBRARY_BY_BATCH[{_b}] must be the baseline library at BASELINE_TAG / BASELINE_REPO_DIGEST; it is {by_batch.get(_b)!r}")
    # the S26 release's pin (any batch that clones the s26 library; none now that BATCH 85 is retired): its own constants, the fixed release-126d7e91
    if not re.fullmatch(r"[0-9a-f]{64}", names["S26REF_REPO_DIGEST"]) or names["S26REF_TAG"] != "digest-" + names["S26REF_REPO_DIGEST"][:12]:
        raise LaunchError(f"S26REF_TAG {names['S26REF_TAG']!r} is not 'digest-' + the first 12 hex of S26REF_REPO_DIGEST {names['S26REF_REPO_DIGEST']!r}")
    if names["S26REF_REPO_DIGEST"] != S26_RELEASE_REPO_DIGEST:
        raise LaunchError(f"S26REF_REPO_DIGEST {names['S26REF_REPO_DIGEST']!r} is not the S26 release's (release-126d7e91) {S26_RELEASE_REPO_DIGEST!r}")
    for _b in [b_ for b_, v_ in by_batch.items() if v_[0] == "s26"]:
        if tuple(by_batch[_b][:3]) != ("s26", names["S26REF_TAG"], names["S26REF_REPO_DIGEST"]):
            raise LaunchError(f"REFERENCE_LIBRARY_BY_BATCH[{_b}] must be the s26 library at S26REF_TAG / S26REF_REPO_DIGEST; it is {by_batch.get(_b)!r}")
    # the S36 release's pin (S37 run 1, BATCH 95): the shipped arms' library, the fixed release-ee3551ab, never the baseline (release-e2a57db1) and never the release being built
    if not re.fullmatch(r"[0-9a-f]{64}", names["S36REF_REPO_DIGEST"]) or names["S36REF_TAG"] != "digest-" + names["S36REF_REPO_DIGEST"][:12]:
        raise LaunchError(f"S36REF_TAG {names['S36REF_TAG']!r} is not 'digest-' + the first 12 hex of S36REF_REPO_DIGEST {names['S36REF_REPO_DIGEST']!r}")
    if names["S36REF_REPO_DIGEST"] != S36_RELEASE_REPO_DIGEST:
        raise LaunchError(f"S36REF_REPO_DIGEST {names['S36REF_REPO_DIGEST']!r} is not the S36 release's (release-ee3551ab) {S36_RELEASE_REPO_DIGEST!r}")
    # the release build (build_main_case_colab_package.sh) re-pins with these two patterns over the whole notebook and demands one hit each: the S36REF lines must be outside them
    _repin = (r"(EXPECTED_REPO_DIGEST = ')[0-9a-f]{64}(')", r"(EXPECTED_TAG = 'digest-)[0-9a-f]{12}(')")
    _s36_lines = [ln for ln in cell.splitlines() if ln.startswith(("S36REF_REPO_DIGEST = ", "S36REF_TAG = ", "S37REF_REPO_DIGEST = ", "S37REF_TAG = ", "S46REF_REPO_DIGEST = ", "S46REF_TAG = ", "S45REF_REPO_DIGEST = ", "S45REF_TAG = ", "S47REF_REPO_DIGEST = ", "S47REF_TAG = "))]      # S37REF (BATCH 98): the same rule, the reference arm must not move onto the release being built
    if len(_s36_lines) != 10 or any(re.search(pat, ln) for pat in _repin for ln in _s36_lines) or any(len(re.findall(pat, cell)) != 1 for pat in _repin):
        raise LaunchError("the S36REF / S37REF pin is spelt so that the release build's EXPECTED_REPO_DIGEST / EXPECTED_TAG re-pin can reach it (or the notebook no longer has exactly one of each): the shipped arm would move onto the release being built")
    for _b in [b_ for b_, v_ in by_batch.items() if v_[0] == "s36"]:
        if tuple(by_batch[_b][:3]) != ("s36", names["S36REF_TAG"], names["S36REF_REPO_DIGEST"]):
            raise LaunchError(f"REFERENCE_LIBRARY_BY_BATCH[{_b}] must be the s36 library at S36REF_TAG / S36REF_REPO_DIGEST; it is {by_batch.get(_b)!r}")
    # the S37 release's pin (S40 gate G40-6, BATCH 98): the reference arm's library, the fixed release-ce33af99, never the release being built (EXPECTED_* moves to the S40 release at its build)
    if not re.fullmatch(r"[0-9a-f]{64}", names["S37REF_REPO_DIGEST"]) or names["S37REF_TAG"] != "digest-" + names["S37REF_REPO_DIGEST"][:12]:
        raise LaunchError(f"S37REF_TAG {names['S37REF_TAG']!r} is not 'digest-' + the first 12 hex of S37REF_REPO_DIGEST {names['S37REF_REPO_DIGEST']!r}")
    if names["S37REF_REPO_DIGEST"] != S37_RELEASE_REPO_DIGEST:
        raise LaunchError(f"S37REF_REPO_DIGEST {names['S37REF_REPO_DIGEST']!r} is not the S37 release's (release-ce33af99) {S37_RELEASE_REPO_DIGEST!r}")
    for _b in [b_ for b_, v_ in by_batch.items() if v_[0] == "s37"]:
        if tuple(by_batch[_b][:3]) != ("s37", names["S37REF_TAG"], names["S37REF_REPO_DIGEST"]):
            raise LaunchError(f"REFERENCE_LIBRARY_BY_BATCH[{_b}] must be the s37 library at S37REF_TAG / S37REF_REPO_DIGEST; it is {by_batch.get(_b)!r}")
    # the S46 and S45 releases' pins (S47 digit gate, BATCH 107, retired): the fixed releases 8296be69 and e8ed9d27, never the release being built; an entry that names the s46 library carries the s45 library as its extra (none live: the table is empty)
    for _n, _want in (("S46", S46_RELEASE_REPO_DIGEST), ("S45", S45_RELEASE_REPO_DIGEST), ("S47", S47_RELEASE_REPO_DIGEST)):
        if not re.fullmatch(r"[0-9a-f]{64}", names[_n + "REF_REPO_DIGEST"]) or names[_n + "REF_TAG"] != "digest-" + names[_n + "REF_REPO_DIGEST"][:12]:
            raise LaunchError(f"{_n}REF_TAG {names[_n + 'REF_TAG']!r} is not 'digest-' + the first 12 hex of {_n}REF_REPO_DIGEST {names[_n + 'REF_REPO_DIGEST']!r}")
        if names[_n + "REF_REPO_DIGEST"] != _want:
            raise LaunchError(f"{_n}REF_REPO_DIGEST {names[_n + 'REF_REPO_DIGEST']!r} is not the release's {_want!r}")
    for _b, _v in by_batch.items():
        _lib_names = [_v[0]] + [x[0] for x in (_v[5] if len(_v) > 5 else ())]
        if "s46" in _lib_names or "s45" in _lib_names:
            if tuple(_v[:3]) != ("s46", names["S46REF_TAG"], names["S46REF_REPO_DIGEST"]) or tuple(tuple(x[:3]) for x in _v[5]) != (("s45", names["S45REF_TAG"], names["S45REF_REPO_DIGEST"]),):
                raise LaunchError(f"REFERENCE_LIBRARY_BY_BATCH[{_b}] must be the s46 library at S46REF_TAG / S46REF_REPO_DIGEST with the s45 library at S45REF_TAG / S45REF_REPO_DIGEST as its extra; it is {_v!r}")
    for _b, _v in by_batch.items():      # BATCH 109 (S46 stage 2): the s47 library is release 34e5121e at the fixed pin, alone (no extra)
        if _v[0] == "s47" and (tuple(_v[:3]) != ("s47", names["S47REF_TAG"], names["S47REF_REPO_DIGEST"]) or len(_v) > 5):
            raise LaunchError(f"REFERENCE_LIBRARY_BY_BATCH[{_b}] must be the s47 library at S47REF_TAG / S47REF_REPO_DIGEST (release 34e5121e) alone; it is {_v!r}")
    for _b in ONE_CORE_ONE_SESSION:
        if _b in launches:
            raise LaunchError(f"BATCH {_b} is ONE session (both arms of every pair share it) and must have no LAUNCHES entry; it has {sorted(launches[_b])}")
    # The live tables contain only pending batches. Multiple staged batches
    # may have neither a reference library nor a one-core session list.
    strict = sorted(set(batches) | set(by_batch) | ({selected} if selected is not None else set()))
    for b, pair in ONE_SESSION.items():
        if b in launches:
            raise LaunchError(f"BATCH {b} is ONE session and must have no LAUNCHES entry; it has {sorted(launches[b])}")
        if b in batches and batches[b][0].split() != list(pair):
            raise LaunchError(f"BATCH {b} is ONE session of {list(pair)} (its decision); the notebook selects {batches[b][0].split()}")
    records, restarted = [], []
    # structure of every multi-launch batch: the launches partition the batch, in order 1..n
    for b, parts in sorted(launches.items()):
        gaps = set(RETIRED_LAUNCHES.get(b, ()))
        if sorted(parts) != [n for n in range(1, max(parts, default=0) + 1) if n not in gaps] or gaps & set(parts):
            raise LaunchError(f"BATCH {b}: launches {sorted(parts)} are not 1..{max(parts, default=0)} less the declared RETIRED_LAUNCHES {sorted(gaps)} (a retired number is never reused)")
        want = batches[b][0].split()
        restart_l = RESTART_LAUNCHES.get(b, ())
        if b in SESSION_SHARERS:
            ca, cb = SESSION_SHARERS[b]
            cold_where = {x: sorted(l for l, (only, _h) in parts.items() if l not in restart_l and x in only.split()) for x in (ca, cb)}
            if cold_where[ca] != cold_where[cb] or len(cold_where[ca]) != 1:
                raise LaunchError(f"BATCH {b}: {ca} (the continuous arm) and {cb} (the restarted arm's leg 1) must share ONE cold launch, i.e. one session and one CPU by construction; they are in launches {cold_where}")
        got = [c for _l, (only, _h) in sorted(parts.items()) if _l not in restart_l for c in only.split()]
        if sorted(got) != sorted(want) or len(set(got)) != len(got):
            raise LaunchError(f"BATCH {b}: the launches {got} do not partition the batch {want} (each child in exactly one launch)")
        for _l in restart_l:
            kids = parts[_l][0].split() if _l in parts else []
            earlier = {c for l2, (o2, _h2) in parts.items() if l2 < _l for c in o2.split()}
            if not kids or not set(kids) <= earlier or len(set(kids)) != len(kids):
                raise LaunchError(f"BATCH {b} launch {_l} is a restart launch (RESTART_LAUNCHES) and may name only children of an earlier launch ({sorted(earlier)}); it names {kids}")
        for lnum, (only, hours) in sorted(parts.items()):
            bad = [c for c in only.split() if c not in known]
            if bad:
                raise LaunchError(f"BATCH {b} launch {lnum} names {bad}, which are not child_ids in mainCaseControls.json")
            if not hours > 0:
                raise LaunchError(f"BATCH {b} launch {lnum}: hours {hours}")
        if b in IDENTITY_PAIRS:
            a, c = IDENTITY_PAIRS[b]
            where = {x: [l for l, (only, _h) in parts.items() if x in only.split()] for x in (a, c)}
            if where[a] != where[c] or len(where[a]) != 1:
                raise LaunchError(f"BATCH {b}: the identity pair {a} / {c} is compared bitwise and must share ONE launch; it is in {where}")
    for b in strict:
        if b not in batches:
            raise LaunchError(f"BATCH {b} is selected or has a reference library but no BATCHES entry")
        concurrency = names["LAUNCH_CONCURRENCY"].get(b, names["CONCURRENCY"])
        for lnum in sorted(launches.get(b, {1: None})):
            lines: list = []
            seeded = lnum in SEED_LAUNCHES.get(b, ())      # Y_MM: session 1 of this chain is a SEEDED cold start (SEED_FROM), refused without it
            try:
                plan = fn["launch_plan"](b, lnum, batches, launches, by_batch, by_launch, concurrency, say=lines.append, one_core=one_core,
                                         restart_from=FAKE_RESTART if lnum in RESTART_LAUNCHES.get(b, ()) or lnum in PROBE_LAUNCHES.get(b, ()) else "",
                                         seed_from=FAKE_SEED if seeded else "")
            except ValueError as error:
                raise LaunchError(f"BATCH {b} launch {lnum}: the notebook refuses it: {error}")
            if not plan["only"].split():
                raise LaunchError(f"BATCH {b} launch {lnum} selects no child")
            unknown = [c for c in plan["only"].split() if c not in known]
            if unknown:
                raise LaunchError(f"BATCH {b} launch {lnum} names {unknown}, which are not child_ids in mainCaseControls.json")
            extra = fn["library_args"](plan["library"], FAKE_SOLVER) if plan["library"] else []
            for _extra_lib in plan.get("extra_libraries", ()):      # a second older release beside the first (BATCH 107 had one; none live)
                extra = extra + fn["library_args"](_extra_lib, FAKE_SOLVER)
            argv = fn["runner_argv"]("/content/project/cases/AM2020_planar_mural_detachment/scripts/run_main_case_colab.py",
                                     "20261008-000000-am2020-main-case", FAKE_BASE + extra + plan["runner_args"], plan["only"])
            if seeded:
                try:
                    fn["launch_plan"](b, lnum, batches, launches, by_batch, by_launch, concurrency, say=lambda _l: None, one_core=one_core, restart_from="", seed_from="")
                except ValueError:
                    pass
                else:
                    raise LaunchError(f"BATCH {b} launch {lnum} is a SEEDED start (SEED_LAUNCHES) and launch_plan ACCEPTED it with SEED_FROM and RESTART_FROM both empty: the child would start with no gate state")
                argv = argv + ["--seed-from", FAKE_SEED]
            probe = lnum in PROBE_LAUNCHES.get(b, ())
            if probe:
                # S28 R5: a restart probe REQUIRES its tarball. The cold build is refused by launch_plan, and the restarted build carries the flag exactly as the notebook appends it.
                try:
                    fn["launch_plan"](b, lnum, batches, launches, by_batch, by_launch, concurrency, say=lambda _l: None, one_core=one_core, restart_from="")
                except ValueError:
                    pass
                else:
                    raise LaunchError(f"BATCH {b} launch {lnum} is a RESTART PROBE (PROBE_LAUNCHES) and launch_plan ACCEPTED it with RESTART_FROM empty: it would run cold and wait for a step stop that never comes")
                argv = argv + ["--restart-from", FAKE_RESTART]
            args = runner_accepts(argv, controls)
            if seeded and args.seed_from != FAKE_SEED:
                raise LaunchError(f"BATCH {b} launch {lnum}: the runner reads --seed-from {args.seed_from!r}, not {FAKE_SEED!r}")
            if probe and args.restart_from != FAKE_RESTART:
                raise LaunchError(f"BATCH {b} launch {lnum}: the runner reads --restart-from {args.restart_from!r}, not {FAKE_RESTART!r}")
            if args.only.strip() != plan["only"]:
                raise LaunchError(f"BATCH {b} launch {lnum}: the runner reads --only {args.only!r}, the plan is {plan['only']!r}")
            _want = (one_core["threads"], "") if b in one_core["batches"] else (0, "")   # S25 section 12.1: a 1-core batch pins NO MKL_CBWR
            if (args.mkl_threads, args.mkl_cbwr) != _want:
                raise LaunchError(f"BATCH {b} launch {lnum}: the runner reads --mkl-threads {args.mkl_threads} --mkl-cbwr {args.mkl_cbwr!r}; "
                                  f"{'a 1-core runtime batch' if b in one_core['batches'] else 'a multi-core batch'} must pass {_want}")
            passed = [n for n, v in (("p2prime", args.p2prime_solver), ("s22", args.s22_solver), ("baseline", args.baseline_solver), ("s26", args.s26_solver), ("s36", args.s36_solver), ("s37", args.s37_solver), ("s46", args.s46_solver), ("s45", args.s45_solver), ("s47", args.s47_solver)) if v]
            records.append({"batch": b, "launch": lnum, "children": plan["only"].split(), "hours": plan["hours"],
                            "library_passed": passed, "argv": argv, "printed": lines, "variant": "probe" if probe else "cold"})
            if b == S40_GATE_BATCH:
                # the digit gate compares COLD starts of one seed: a RESTART_FROM (alone, or beside the SEED_FROM) must be refused by launch_plan
                for _rf, _sf in ((FAKE_RESTART, ""), (FAKE_RESTART, FAKE_SEED)):
                    try:
                        fn["launch_plan"](b, lnum, batches, launches, by_batch, by_launch, concurrency, say=lambda _l: None, one_core=one_core, restart_from=_rf, seed_from=_sf)
                    except ValueError:
                        pass
                    else:
                        raise LaunchError(f"BATCH {b} launch {lnum} is a SEEDED COLD start (the digit gate compares cold starts) and launch_plan ACCEPTED RESTART_FROM = {_rf!r} with SEED_FROM = {_sf!r}")
            if lnum in RESTART_OPTIONAL.get(b, ()):
                if "--restart-from" in argv or args.restart_from != "":
                    raise LaunchError(f"BATCH {b} launch {lnum}: the cold build (RESTART_FROM empty) carries --restart-from")
                if not any("COLD" in line for line in lines):
                    raise LaunchError(f"BATCH {b} launch {lnum}: the cold build does not say it is a COLD start: {lines}")
                # the same launch as a LATER session of its chain: RESTART_FROM = the previous session's tarball, appended the way the notebook appends it
                rlines: list = []
                try:
                    rplan = fn["launch_plan"](b, lnum, batches, launches, by_batch, by_launch, concurrency, say=rlines.append, one_core=one_core, restart_from=FAKE_RESTART)
                except ValueError as error:
                    raise LaunchError(f"BATCH {b} launch {lnum} with a RESTART_FROM: the notebook refuses it: {error}")
                if rplan["only"] != plan["only"] or rplan["library"] != plan["library"]:
                    raise LaunchError(f"BATCH {b} launch {lnum}: the restarted build selects {rplan['only']!r} / {rplan['library']!r}, the cold build {plan['only']!r} / {plan['library']!r}")
                rargv = fn["runner_argv"]("/content/project/cases/AM2020_planar_mural_detachment/scripts/run_main_case_colab.py",
                                          "20261008-000000-am2020-main-case", FAKE_BASE + extra + rplan["runner_args"] + ["--restart-from", FAKE_RESTART], rplan["only"])
                rargs = runner_accepts(rargv, controls)
                if rargs.restart_from != FAKE_RESTART:
                    raise LaunchError(f"BATCH {b} launch {lnum}: the runner reads --restart-from {rargs.restart_from!r}, not {FAKE_RESTART!r}")
                if not any("RESTARTED" in line for line in rlines) or not any(FAKE_RESTART in line for line in rlines):
                    raise LaunchError(f"BATCH {b} launch {lnum}: the restarted build does not say it is a RESTARTED session from the tarball: {rlines}")
                restarted.append({"batch": b, "launch": lnum, "children": rplan["only"].split(), "hours": rplan["hours"], "library_passed": passed, "argv": rargv, "printed": rlines, "variant": "restart"})
    records.extend(restarted)
    check_s40_gate(records, controls, batches, launches)
    check_ax_batch(records, controls, batches, launches)
    # S25 BATCH 76: three sessions, their children in the order they run, the baseline library on launch 1 only
    for b, sessions in ONE_CORE_SESSIONS.items():
        if b not in batches:
            continue
        got = {r["launch"]: r for r in records if r["batch"] == b and r.get("variant", "cold") == "cold"}
        cold_sessions = {l_: k_ for l_, k_ in sessions.items() if l_ not in PROBE_LAUNCHES.get(b, ())}      # a restart probe is not a cold launch; it is checked below
        if sorted(got) != sorted(cold_sessions):
            raise LaunchError(f"BATCH {b} runs launches {sorted(got)}; its decision is the sessions {sorted(cold_sessions)}")
        for lnum, kids in cold_sessions.items():
            if tuple(got[lnum]["children"]) != kids:
                raise LaunchError(f"BATCH {b} launch {lnum} runs {got[lnum]['children']} but its session is {list(kids)}, in this order "
                                  f"(a pair runs A then B; the runner follows the matrix order)")
            if got[lnum]["library_passed"] != ONE_CORE_LIBRARY_LAUNCHES[b][lnum]:
                raise LaunchError(f"BATCH {b} launch {lnum} passes the reference libraries {got[lnum]['library_passed']}, "
                                  f"its session passes {ONE_CORE_LIBRARY_LAUNCHES[b][lnum]}")
            if "--mkl-cbwr" in got[lnum]["argv"]:
                raise LaunchError(f"BATCH {b} launch {lnum} passes --mkl-cbwr; a 1-core batch pins no MKL CNR branch (design section 12.1)")
        _wall = {c["child_id"]: c.get("wall_budget_h") for c in json.loads(controls.read_text())["children"]}
        for lnum, kids in sessions.items():      # a launch is priced at its children's wall budgets (the session print and the 11 h cap read it); a child without a top-level wall_budget_h (AX_STEADY: check_ax_batch) is skipped
            _rec = next(x for x in records if x["batch"] == b and x["launch"] == lnum)
            if all(isinstance(_wall.get(k), (int, float)) for k in kids) and abs(_rec["hours"] - sum(_wall[k] for k in kids)) > 1e-9:
                raise LaunchError(f"BATCH {b} launch {lnum} is priced at {_rec['hours']} h, which is not the child's wall budget (the sum over {list(kids)} is {sum(_wall[k] for k in kids)} h)")
        probes = {r["launch"]: r for r in records if r["batch"] == b and r.get("variant") == "probe"}
        if sorted(probes) != sorted(PROBE_LAUNCHES.get(b, ())):
            raise LaunchError(f"BATCH {b} runs the restart probes {sorted(probes)}; PROBE_LAUNCHES is {sorted(PROBE_LAUNCHES.get(b, ()))}")
        for r in probes.values():
            if tuple(r["children"]) != sessions[r["launch"]] or r["library_passed"] != ONE_CORE_LIBRARY_LAUNCHES[b][r["launch"]] or "--mkl-cbwr" in r["argv"]:
                raise LaunchError(f"BATCH {b} launch {r['launch']} (a restart probe): runs {r['children']} with libraries {r['library_passed']}; its session is {list(sessions[r['launch']])} with {ONE_CORE_LIBRARY_LAUNCHES[b][r['launch']]}")
        for r in (x for x in records if x["batch"] == b and x.get("variant") == "restart"):
            if tuple(r["children"]) != sessions[r["launch"]] or r["library_passed"] != ONE_CORE_LIBRARY_LAUNCHES[b][r["launch"]] or "--mkl-cbwr" in r["argv"]:
                raise LaunchError(f"BATCH {b} launch {r['launch']} restarted: runs {r['children']} with libraries {r['library_passed']}; its session is {list(sessions[r['launch']])} with {ONE_CORE_LIBRARY_LAUNCHES[b][r['launch']]}")
        if names["LAUNCH_CONCURRENCY"].get(b) != 1:
            raise LaunchError(f"BATCH {b} must be forced to CONCURRENCY 1 by LAUNCH_CONCURRENCY")
        if b not in names["ONE_CORE_BATCHES"]:
            raise LaunchError(f"BATCH {b} is a 1-core runtime batch (ONE_CORE_SESSIONS) but ONE_CORE_BATCHES {tuple(names['ONE_CORE_BATCHES'])} lacks it: "
                              f"it would run with the multi-core thread count and a pinned MKL_CBWR")
    return records


# BATCH 108 (the S47 cores test) is retired: its check (a multi-core batch, --min-physical-cores 2) went with it; the BATCH 109 / 110 sessions are checked by ONE_CORE_SESSIONS and the generic launch checks.


def check_ax_batch(records: list, controls: Path, batches: dict, launches: dict) -> None:
    """BATCH 93 (the round vessel's geometry gate, release 1). ONE cold launch, ONE child on the stock solver: the controls' series ax_ret children, which in release 1 are exactly the steady child (ax_role steady;
    the generator refuses every other role through AX_ROLES_ADMITTED, so a second ax_ret child here means a release-2 role was admitted and this batch must be re-planned, not silently extended). Its hours are the child's
    wall budget; every number the launch prints (the iteration cap, the hours, the cold start) is derived from the controls."""
    b = AX_BATCH
    if b not in launches:
        return
    kids = [c for c in json.loads(controls.read_text())["children"] if c.get("series") == "ax_ret"]
    mine = [r for r in records if r["batch"] == b]
    if [r["launch"] for r in mine] != [1] or mine[0].get("variant", "cold") != "cold" or len(kids) != 1 or kids[0].get("ax_role") != "steady":
        raise LaunchError(f"BATCH {b}: launches {[(r['launch'], r.get('variant', 'cold')) for r in mine]} and ax_ret children {[(c['child_id'], c.get('ax_role')) for c in kids]}; the decision is ONE cold launch of the ONE steady child "
                          f"(release 1; a clot role is refused by the generator and needs its own release)")
    c, r = kids[0], mine[0]
    if r["children"] != [c["child_id"]]:
        raise LaunchError(f"BATCH {b} launch 1 runs {r['children']}; the series ax_ret has the one child {c['child_id']} (release 1)")
    if abs(r["hours"] - c["steady"]["wall_budget_h"]) > 1e-9:
        raise LaunchError(f"BATCH {b} launch 1: hours {r['hours']} is not the child's wall budget {c['steady']['wall_budget_h']} (steady.wall_budget_h)")
    t = "\n".join(l for l in r["printed"] if not l.startswith("Batch "))
    for needle in ("a COLD start only", f"at most {c['steady']['iteration_cap']:,} SIMPLE iterations", f"about {c['steady']['wall_budget_h']:.1f} h of child wall time", "ax_taper.py", "ax_mesh_gate.py", "BEFORE foamRun",
                   "no reference library", "a non-zero run-exit-code.txt with no log.foamRun is the mesh verdict"):
        if needle not in t:
            raise LaunchError(f"BATCH {b} launch 1 does not print {needle!r} (derived from the controls); it prints {r['printed']}")


def check_s40_gate(records: list, controls: Path, batches: dict, launches: dict) -> None:
    """BATCH 98 (the S40 digit gate G40-6; design 2026-11-26-S40-cleanup-toward-3d.md Amendment 1). ONE launch on the 1-core runtime, THREE children one after the other in the controls' order, each a SEEDED cold start that stops after
    stop_after_step steps: the two reference children (solver_library s37, the s37 reference library) then the live build. The children are the controls' series y_mca lt children that carry a stop_after_step (read from the controls, never from the ids);
    the hours are the sum of their wall budgets; every number the launch prints (the clot's width and length, the step count, the wall budget, the seed child and run, the hours) is derived from the controls."""
    b = S40_GATE_BATCH
    if b not in launches:
        return
    kids = {c["child_id"]: c for c in json.loads(controls.read_text())["children"] if c.get("child_id")}
    order = [i for i, c in kids.items() if c.get("series") == "y_mca" and c.get("mm_role") == "lt" and "stop_after_step" in c]
    mine = {(r["launch"], r.get("variant", "cold")): r for r in records if r["batch"] == b}
    if sorted(mine) != [(1, "cold")] or len(order) != 3 or batches[b][0].split() != order:
        raise LaunchError(f"BATCH {b}: launch variants {sorted(mine)} and the controls' step-count clot children {order} (batch row {batches[b][0].split()}); the decision is ONE cold seeded launch of the three children, in the controls' order")
    refs, live = [i for i in order if kids[i].get("solver_library")], [i for i in order if not kids[i].get("solver_library")]
    if refs != order[:2] or live != order[2:] or {kids[i]["solver_library"] for i in refs} != {"s37"}:
        raise LaunchError(f"BATCH {b}: the children {order} name solver_library {[kids[i].get('solver_library') for i in order]}; the decision is the two references on s37 first, then the live build with no solver_library "
                          f"(a live child on the old library would make the gate compare the old build with itself)")
    for key in ("clot_override", "clot_length_phys_m", "mm_seed_child", "stop_after_step", "wall_budget_h", "end_time_s", "expectation", "role"):
        if len({json.dumps(kids[i].get(key), sort_keys=True) for i in order}) != 1:
            raise LaunchError(f"BATCH {b}: the three children differ in {key}: {[kids[i].get(key) for i in order]}; they differ in the child id and the library key alone")
    c0 = kids[order[0]]
    r = mine[(1, "cold")]
    hours = sum(kids[i]["wall_budget_h"] for i in order)
    if r["children"] != order or abs(r["hours"] - hours) > 1e-9 or r["library_passed"] != ["s37"]:
        raise LaunchError(f"BATCH {b} launch 1 runs {r['children']} for {r['hours']} h with libraries {r['library_passed']}; the controls' children {order} have the wall budgets {[kids[i]['wall_budget_h'] for i in order]} "
                          f"(the hours are the sum of the children's wall budgets, {hours:g}) and the references name s37")
    run = re.search(r"\brun (\d{8}-\d{6})\b", c0["_what_a_failing_run_looks_like"])
    if run is None:
        raise LaunchError(f"BATCH {b}: {order[0]}'s _what_a_failing_run_looks_like must name the seed run ('run YYYYMMDD-HHMMSS', check W3)")
    ov, seed = c0["clot_override"], c0["mm_seed_child"]
    t = "\n".join(l for l in r["printed"] if not l.startswith("Batch "))
    for needle in (f"up to {hours:.1f} h of child wall time", f"{ov['width_D0']:g} D0 x {ov['length_D0']:.3g} D0", f"stopped after {c0['stop_after_step']} steps", f"wall budget {c0['wall_budget_h']:g} h each",
                   f"{seed}'s last full write", f"run {run.group(1)}", "SEEDED COLD start", "reference library s37 (tag digest-", "--s37-solver is passed"):
        if needle not in t:
            raise LaunchError(f"BATCH {b} launch 1 does not print {needle!r} (derived from the controls); it prints {r['printed']}")
    if "--seed-from" not in r["argv"] or "--restart-from" in r["argv"] or "--s37-solver" not in r["argv"]:
        raise LaunchError(f"BATCH {b} launch 1: the cold build must carry --seed-from and --s37-solver and no --restart-from; it carries {r['argv']}")


def check_one_core(cell: str, controls: Path = CONTROLS, concurrency: int = 1) -> dict:
    """S25 (the 1-core runtime batches). BATCHES has no entry for batch 76/77 until its children exist, so the
    mechanism is exercised on a SYNTHETIC entry that names an existing child: the notebook's own launch_plan for
    each batch in ONE_CORE_BATCHES at `concurrency`, the exact runner argv it builds, parsed by the runner's own
    argparse. It must carry --mkl-threads and NO --mkl-cbwr (S25 section 12.1), and a batch outside ONE_CORE_BATCHES must not carry --mkl-threads."""
    names = notebook_names(cell)
    fn = launch_functions(cell)
    one_core = {"batches": names["ONE_CORE_BATCHES"], "threads": names["ONE_CORE_MKL_THREADS"]}
    if not one_core["batches"]:
        raise LaunchError("ONE_CORE_BATCHES is empty")
    if one_core["threads"] != 1:
        raise LaunchError(f"the 1-core runtime batches run ONE solver thread (S25 section 7) and pin NO MKL_CBWR (section 12.1: the solver's own "
                          f"mkl_cbwr_set(AUTO) overrides it): ONE_CORE_MKL_THREADS must be 1; got {one_core['threads']!r}")
    if any(names["LAUNCH_CONCURRENCY"].get(_b) != 1 for _b in one_core["batches"]):
        raise LaunchError(f"LAUNCH_CONCURRENCY must force every 1-core batch {tuple(one_core['batches'])} to 1")
    child = next(c["child_id"] for c in json.loads(controls.read_text())["children"] if c.get("child_id") and not c.get("solver_library"))      # any live child that names no reference library
    out = {}
    for b in one_core["batches"]:
        batches = {b: (child, 7.5, "S25 synthetic 1-core entry")}
        lines: list = []
        try:
            first = min(ONE_CORE_SESSIONS.get(b, {1: ()}))      # the batch's first LIVE launch (BATCH 93: 1)
            probe1 = first in PROBE_LAUNCHES.get(b, ())      # S32 (BATCH 90): the first launch is a restart probe, refused without its RESTART_FROM
            seed1 = first in SEED_LAUNCHES.get(b, ())      # BATCH 98: the first launch is a SEEDED cold start (the OLD gate tarball), refused without its SEED_FROM
            chain = {b: {first: (child, 7.5), first + 1: (child, 7.5)}} if b in RESTART_OPTIONAL or probe1 or seed1 else {}      # a chain or seeded batch is refused without its LAUNCHES entry
            plan = fn["launch_plan"](b, first, batches, chain, {}, {}, concurrency, say=lines.append, one_core=one_core, restart_from=FAKE_RESTART if probe1 else "", seed_from=FAKE_SEED if seed1 else "")
        except ValueError as error:
            raise LaunchError(f"BATCH {b} (1-core): the notebook refuses it: {error}")
        argv = fn["runner_argv"]("/content/project/cases/AM2020_planar_mural_detachment/scripts/run_main_case_colab.py",
                                 "20261010-000000-am2020-main-case", FAKE_BASE + plan["runner_args"], plan["only"])
        args = runner_accepts(argv, controls)
        if (args.mkl_threads, args.mkl_cbwr) != (one_core["threads"], ""):
            raise LaunchError(f"BATCH {b} (1-core): the argv {argv} must carry --mkl-threads {one_core['threads']} and NO --mkl-cbwr "
                              f"(section 12.1; the runner reads {args.mkl_threads}, {args.mkl_cbwr!r})")
        if "--mkl-cbwr" in argv:
            raise LaunchError(f"BATCH {b} (1-core): the argv {argv} carries --mkl-cbwr; a 1-core batch pins no MKL CNR branch (section 12.1)")
        if args.restart_from != "":
            raise LaunchError(f"BATCH {b} (1-core): a restart in the default argv")
        out[b] = argv
    return out


def _replace_all(cell: str, old: str, new: str, count: int) -> str:
    if cell.count(old) != count:
        raise AssertionError(f"self-test mutation anchor {old!r} occurs {cell.count(old)} times, not {count}")
    return cell.replace(old, new)


def mutate(cell: str, pattern: str, repl: str) -> str:
    out, n = re.subn(pattern, repl, cell, count=1, flags=re.M)
    if n != 1:
        raise AssertionError(f"self-test mutation anchor not found: {pattern!r}")
    return out


# The literals that grow with every batch (LAUNCH_CONCURRENCY, ONE_CORE_BATCHES, BATCH) are read out of the
# cell and changed in exactly ONE place, never spelt in full here: twenty anchors spelt at their BATCH 83 value
# stopped the S26 release when BATCH 84 was added (CE, 2026-10-17), and a spelt mutation could change more than
# its label says (the old "BATCH 76 loses its forcing" also dropped 82 and 83).
def _live_literal(cell: str, name: str):
    found = re.findall(rf"^{name} = ([^\n]*)$", cell, flags=re.M)
    if len(found) != 1:
        raise AssertionError(f"self-test mutation anchor {name} = ... occurs {len(found)} times, not 1")
    return f"{name} = {found[0]}", ast.literal_eval(found[0])


def _set_literal(cell: str, name: str, new_value: str) -> str:
    line, _ = _live_literal(cell, name)
    return mutate(cell, "^" + re.escape(line) + "$", f"{name} = {new_value}")


def _concurrency(cell: str, batch: int, value: int | None) -> str:
    """LAUNCH_CONCURRENCY with ONE change: `batch` removed (value None) or set to `value`."""
    _, d = _live_literal(cell, "LAUNCH_CONCURRENCY")
    if batch not in d:
        raise AssertionError(f"self-test: LAUNCH_CONCURRENCY has no entry for BATCH {batch}")
    if value is None:
        del d[batch]
    else:
        d[batch] = value
    return _set_literal(cell, "LAUNCH_CONCURRENCY", "{" + ", ".join(f"{k}: {v}" for k, v in d.items()) + "}")


def _one_core(cell: str, drop: int | None = None, add: int | None = None) -> str:
    """ONE_CORE_BATCHES with ONE batch dropped or ONE added."""
    _, t = _live_literal(cell, "ONE_CORE_BATCHES")
    if (drop is None) == (add is None) or (drop is not None and drop not in t) or (add is not None and add in t):
        raise AssertionError(f"self-test: ONE_CORE_BATCHES {t!r} cannot drop {drop!r} / add {add!r}")
    return _set_literal(cell, "ONE_CORE_BATCHES", repr(tuple(sorted((set(t) - {drop}) | ({add} if add is not None else set())))))


def negatives(cell: str, controls: Path = CONTROLS, selected: int = 109) -> list:
    """Each defect, applied to a copy of the notebook cell or to a launch's argv, must be REFUSED for its stated reason. Returns (label, the refusal) per case; raises AssertionError if one is accepted or
    refused for another reason. Since the active-set retirement (2026-11-25) the live batches are 109 (S46 stage 2, the default, 1-core), 110 (S5-2, staged) and 93 (the held round-vessel gate); 108, 107 and every older batch are retired: every case here is aimed at one of them or at a mechanism
    they use; the cases that were aimed at a retired batch are in the release zip that last held this file (release 93bfa33a, packages/archive_AM2020_main_case_93bfa33a.zip once the next release archives it)."""
    base = check_launches(cell, controls, selected)
    newest = _live_literal(cell, "BATCH")[1]   # the default BATCH: the newest entry that is not staged
    gate = next(r for r in base if r["batch"] == 111 and r["launch"] == 2 and r.get("variant", "cold") == "cold")
    if "--seed-from" not in gate["argv"] or "--restart-from" in gate["argv"] or any(f.endswith("-solver") for f in gate["argv"]):
        raise AssertionError("the notebook as it stands must seed BATCH 111 launch 2 (W86_N1 from t=0: --seed-from, no --restart-from; docket 20261211-0956-sapelo2-setup D6) with the live build and no reference library")
    arc_b = json.loads(ARCHIVE.read_text())["batches"]
    live_ids = {c.get("child_id") for c in json.loads(controls.read_text())["children"]}
    # a retired batch whose FIRST child is not live now (a retired batch's child can be re-used as a source, S5_2 of BATCH 110 is R17's: putting it "back" would change nothing)
    retired_no = max(int(k) for k, v in arc_b.items() if v["children"] and v["children"][0] not in live_ids)
    retired_child = arc_b[str(retired_no)]["children"][0]
    cases = [
        # S25, the 1-core runtime: CONCURRENCY 1, ONE solver thread, NO pinned MKL_CBWR (design section 12.1)
        ("a 1-core batch at CONCURRENCY 2", lambda: check_one_core(cell, controls, concurrency=2), "CONCURRENCY must be 1"),
        ("a 1-core batch at CONCURRENCY 3", lambda: check_one_core(cell, controls, concurrency=3), "CONCURRENCY must be 1"),
        ("a 1-core batch that loses its thread pin", lambda: check_one_core(
            _replace_all(cell, "runner_args = ['--mkl-threads', str(one_core['threads'])]", "runner_args = []", 1), controls),
         "must carry --mkl-threads"),
        ("a 1-core batch that pins an MKL CNR branch again", lambda: check_one_core(
            _replace_all(cell, "runner_args = ['--mkl-threads', str(one_core['threads'])]",
                         "runner_args = ['--mkl-threads', str(one_core['threads']), '--mkl-cbwr', 'AVX2,STRICT']", 1), controls),
         "NO --mkl-cbwr"),
        ("a 1-core batch with 6 solver threads", lambda: check_one_core(
            mutate(cell, r"^ONE_CORE_MKL_THREADS = 1$", "ONE_CORE_MKL_THREADS = 6"), controls),
         "ONE_CORE_MKL_THREADS must be 1"),
        ("BATCH 93 loses its CONCURRENCY 1 forcing (the 1-core check)", lambda: check_one_core(_concurrency(cell, 93, None), controls), "must force every 1-core batch"),
        ("BATCH 93 launch 1 run with a RESTART_FROM (a restart would skip the mesh gate)", lambda: fn_launch80(cell, 1, controls, restart_from=FAKE_RESTART, batch=93), "must be empty"),
        ("BATCH 93 with a SEED_FROM (nothing reads it)", lambda: fn_launch80(cell, 1, controls, batch=93, seed_from=FAKE_SEED), "SEED_FROM is read only by a SEEDED launch"),
        # the tables the notebook may not grow past the selector's: the seeded launches are BATCH 109 launches 2-5 and 110 launch 1, the one probe launch is BATCH 109 launch 1
        ("the notebook's SEED_LAUNCHES gains BATCH 93 launch 1 (a seeded start the selector does not hold)", lambda: check_launches(
            _replace_all(cell, "SEED_LAUNCHES = {", "SEED_LAUNCHES = {93: (1,), ", 1), controls, selected), "SEED_LAUNCHES"),
        ("the notebook gains a RESTART_OPTIONAL chain the selector does not know (a restart of S48_AP nothing checks)", lambda: check_launches(
            mutate(cell, r"^SEED_LAUNCHES = ", "RESTART_OPTIONAL = {109: (1,)}\nSEED_LAUNCHES = "), controls, selected), "RESTART_OPTIONAL"),
        ("the notebook's PROBE_LAUNCHES gains BATCH 93 launch 1 (a cold mesh gate that would be refused a RESTART_FROM it must not have)", lambda: check_launches(
            _replace_all(cell, "PROBE_LAUNCHES = {}", "PROBE_LAUNCHES = {93: (1,)}", 1), controls, selected), "PROBE_LAUNCHES"),
        ("the notebook's PROBE_LAUNCHES gains BATCH 111 launch 2 (W86_N1 from t=0 would be refused its seed; the continuation row 'loses' retired with the continuations)", lambda: check_launches(
            _replace_all(cell, "PROBE_LAUNCHES = {}", "PROBE_LAUNCHES = {111: (2,)}", 1), controls, selected), "PROBE_LAUNCHES"),
        # BATCH 109 launch 1 (the S46 stage 2 cost gate): a restart of W86_M22's write 1034 of run 20261202-215401; a cold start, another run's tarball or a seed is refused; BATCH 108 (the cores test) and 107 (the digit gate) are retired
        ("BATCH 107 (the S47 digit gate, returned and retired whole)", lambda: fn_launch80(cell, 1, controls, batch=107, restart_from=FAKE_RESTART), "is RETIRED"),
        ("BATCH 108 (the S47 cores test, returned and retired whole)", lambda: fn_launch80(cell, 1, controls, batch=108, restart_from=FAKE_RESTART), "is RETIRED"),
        # BATCH 111 at t=0 (docket 20261211-0956-sapelo2-setup D6): every launch is a SEEDED cold start; the continuation rows (RESTART_FROM required, a SEED_FROM refused) retired with the continuations
        ("BATCH 111 launch 2 (W86_N1 from t=0, SEEDED) with no SEED_FROM (it would run unseeded)", lambda: fn_launch80(cell, 2, controls, batch=111), "is a SEEDED COLD start"),
        ("BATCH 111 launch 2 with a continuation's inputs (RESTART_FROM = a source run, no SEED_FROM)", lambda: fn_launch80(cell, 2, controls, batch=111, restart_from=FAKE_RESTART), "is a SEEDED COLD start"),
        ("BATCH 111 launch 2 (W86_N1) with a SEED_FROM that is not the old gate run 20261112-121136", lambda: fn_launch80(cell, 2, controls, batch=111, seed_from=FAKE_SEED.replace("20261112-121136", "20261205-091942")), "is a SEEDED COLD start"),
        ("BATCH 111 at CONCURRENCY 2 (the 1-core branch)", lambda: fn_launch80(cell, 2, controls, concurrency=2, batch=111, seed_from=FAKE_SEED), "CONCURRENCY must be 1"),
        ("BATCH 111 launch 1 (a retired launch: W86_TK44_E left on 2026-12-15, its number is never reused)", lambda: fn_launch80(cell, 1, controls, batch=111, seed_from=FAKE_SEED), "has launches [2]"),
        ("BATCH 111 launch 11 (there is one, launch 2)", lambda: fn_launch80(cell, 11, controls, batch=111, seed_from=FAKE_SEED), "has launches [2]"),
        ("BATCH 111 launch 2 (W86_N1, a SEEDED cold start) with a RESTART_FROM", lambda: fn_launch80(cell, 2, controls, batch=111, restart_from=FAKE_RESTART, seed_from=FAKE_SEED), "is a SEEDED COLD start"),
        ("BATCH 111 launch 2 with RESUME_FROM and RESTART_FROM both (two ways to name one state)", lambda: fn_launch80(cell, 2, controls, batch=111, restart_from=FAKE_RESTART, resume_from="/content/drive/MyDrive/x/checkpoint"), "two ways to name a restart state"),
        ("BATCH 111 launch 2 (W86_N1, seeded at t=0) resumed from the OLD gate tarball (the run it was seeded from: the runner would repeat session 1, 57a item 2)", lambda: fn_launch80(cell, 2, controls, batch=111, resume_from=FAKE_SEED), "names the SOURCE run"),
        ("the notebook's SAPELO2_ONLY_BATCHES loses BATCH 111 (a 166 h batch would be launched on Colab)", lambda: check_launches(
            _replace_all(cell, "SAPELO2_ONLY_BATCHES = {111: ", "SAPELO2_ONLY_BATCHES = {0: ", 1), controls, selected), "SAPELO2_ONLY_BATCHES"),
        ("BATCH 99 (S41, returned and retired whole)", lambda: fn_launch80(cell, 3, controls, batch=99, restart_from=FAKE_RESTART), "is RETIRED"),
        ("BATCH 111 launch 2 starts passing a reference library (no child of BATCH 111 names one: it would be built for nothing)", lambda: check_launches(
            _replace_all(cell, "REFERENCE_LIBRARY_BY_LAUNCH = {", "REFERENCE_LIBRARY_BY_LAUNCH = {(111, 2): True, ", 1), controls, selected), "REFERENCE_LIBRARY_BY_LAUNCH"),
        ("BATCH 111 launch 2 priced at other than the child's wall budget", lambda: check_launches(
            _replace_all(cell, '2: ("W86_N1", 166.0)', '2: ("W86_N1", 3.0)', 1), controls, selected), "which is not the child's wall budget"),
        ("BATCH 93 launch 2 (there is one)", lambda: fn_launch80(cell, 2, controls, batch=93), "has launches [1]"),
        ("BATCH 93 at CONCURRENCY 2 (the 1-core branch)", lambda: fn_launch80(cell, 1, controls, concurrency=2, batch=93), "CONCURRENCY must be 1"),
        ("BATCH 93 at CONCURRENCY 2 with 93 out of ONE_CORE_BATCHES (its own refusal)", lambda: fn_launch80(
            _one_core(cell, drop=93), 1, controls, concurrency=2, batch=93), "ONE child on the 1-core runtime"),
        ("BATCH 93 not forced to concurrency 1 by LAUNCH_CONCURRENCY", lambda: check_launches(
            _concurrency(cell, 93, None), controls, selected), "CONCURRENCY must be 1"),
        ("BATCH 93 out of ONE_CORE_BATCHES (no --mkl-threads 1)", lambda: check_launches(
            _one_core(cell, drop=93), controls, selected), "lacks it"),
        ("BATCH 93 priced at other than the child's wall budget", lambda: check_launches(
            _replace_all(cell, '93: {1: ("AX_STEADY", 2.0)}', '93: {1: ("AX_STEADY", 3.0)}', 1), controls, selected), "is not the child's wall budget"),
        ("BATCH 93 runs a planar child (not in the series ax_ret)", lambda: check_launches(
            _replace_all(_replace_all(cell, '93: {1: ("AX_STEADY", 2.0)}', '93: {1: ("MCA_STEADY", 2.0)}', 1), '93: ("AX_STEADY", 2.0,', '93: ("MCA_STEADY", 2.0,', 1), controls, selected), "the series ax_ret has the one child AX_STEADY"),
        ("BATCH 93 prints another iteration cap than the child's", lambda: check_launches(
            _replace_all(cell, "at most 20,000 SIMPLE iterations", "at most 10,000 SIMPLE iterations", 1), controls, selected), "does not print 'at most 20,000 SIMPLE iterations'"),
        ("BATCH 93's child's iteration cap changed in the controls (the printed number is derived)", lambda: check_launches(
            cell, _controls_edit_child(controls, "AX_STEADY", steady=dict(_ax_steady(controls), iteration_cap=15000)), selected), "does not print 'at most 15,000 SIMPLE iterations'"),
        ("BATCH 93's child's wall budget changed in the controls", lambda: check_launches(
            cell, _controls_edit_child(controls, "AX_STEADY", steady=dict(_ax_steady(controls), wall_budget_h=2.5)), selected), "is not the child's wall budget"),
        ("BATCH 93 loses the mesh-gate statement (the failure reads as a solver crash)", lambda: check_launches(
            _replace_all(cell, "BEFORE foamRun (log.axTaper", "before the solver (log.axTaper", 1), controls, selected), "does not print 'BEFORE foamRun'"),
        ("a second ax_ret child (a clot role admitted) is in the controls but not in the batch", lambda: check_launches(
            cell, _controls_with_ax_clot(controls), selected), "the decision is ONE cold launch of the ONE steady child"),
        # the default batch and the staged / held batches
        (f"BATCH = 93 (the round vessel gate as the default while {newest} is the newest entry that is not staged)", lambda: check_default_batch(_set_literal(cell, "BATCH", "93")), f"newest entry that is not staged is {newest}"),
        (f"BATCH = {newest} with {newest} declared staged (the default would be a staged batch)", lambda: check_default_batch(cell, staged=(newest,)), "is STAGED"),
        ("the notebook's STAGED_BATCHES gains the default batch", lambda: check_launches(
            mutate(cell, r"^STAGED_BATCHES = \(", f"STAGED_BATCHES = ({newest}, "), controls, selected), "STAGED_BATCHES"),
        # a RETIRED batch: its rows are in the archive, no live table names it, launch_plan refuses it with the word RETIRED (C6, C7)
        (f"BATCH = {retired_no} (a retired batch as the default while {newest} is the newest entry that is not staged)", lambda: check_default_batch(_set_literal(cell, "BATCH", str(retired_no))), f"newest entry that is not staged is {newest}"),
        ("the notebook empties RETIRED_BATCHES (every retired batch could be launched)", lambda: check_launches(
            re.sub(r"^RETIRED_BATCHES = \{.*?^\}$", "RETIRED_BATCHES = {}", cell, count=1, flags=re.M | re.S), controls, selected), "RETIRED_BATCHES"),
        (f"BATCH {retired_no} drops out of RETIRED_BATCHES (the archive still holds its rows)", lambda: check_launches(
            re.sub(rf"^    {retired_no}: '[^\n]*',$\n", "", cell, count=1, flags=re.M), controls, selected), "RETIRED_BATCHES"),
        ("a number RETIRED_BATCHES holds that the archive does not", lambda: check_launches(
            mutate(cell, r"^RETIRED_BATCHES = \{", "RETIRED_BATCHES = {999: 'x',"), controls, selected), "RETIRED_BATCHES"),
        ("launch_plan no longer refuses a retired batch", lambda: check_launches(
            _replace_all(cell, "    if batch in RETIRED_BATCHES:\n", "    if False:\n", 1), controls, selected), "did not refuse it"),
        (f"a retired BATCH {retired_no} child is back in the controls (half-retired)", lambda: check_launches(
            cell, _controls_with_child(controls, retired_child), selected), "live children in the controls"),
        (f"BATCH {retired_no} reinstated in LAUNCHES (a retired batch in a live table)", lambda: check_launches(
            mutate(cell, r"^LAUNCHES = \{", f'LAUNCHES = {{\n    {retired_no}: {{1: ("X", 0.3)}},'), controls, selected), "is still in"),
        (f"BATCH {retired_no} reinstated in the 1-core batches (a retired batch in a live table)", lambda: check_launches(
            _one_core(cell, add=retired_no), controls, selected), "is still in"),
        (f"BATCH {retired_no} reinstated in PROBE_RUNS (C7: a table the live-table check did not read)", lambda: check_launches(
            mutate(cell, r"^RETIRED_BATCHES = \{", f"PROBE_RUNS = {{\n    ({retired_no}, 1): ('X', 'X', 'x', '1', 1, 2),\n}}\nRETIRED_BATCHES = {{"), controls, selected), "is still in"),
        (f"BATCH {retired_no} given a BATCHES row again", lambda: check_launches(
            mutate(cell, r"^BATCHES = \{", f'BATCHES = {{\n    {retired_no}: ("X", 1.0, "x"),'), controls, selected), "is still in"),
        # the pins of the fixed releases (the notebook's constants are checked against the digests spelt in this file)
        ("the baseline tag is not its digest's prefix", lambda: check_launches(
            mutate(cell, r"^BASELINE_TAG = 'digest-[0-9a-f]{12}'$", "BASELINE_TAG = 'digest-000000000000'"), controls, selected),
         "is not 'digest-' + the first 12 hex"),
        ("the s26 tag is not its digest's prefix", lambda: check_launches(
            mutate(cell, r"^S26REF_TAG = 'digest-[0-9a-f]{12}'$", "S26REF_TAG = 'digest-000000000000'"), controls, selected),
         "is not 'digest-' + the first 12 hex"),
        ("the s26 tag and digest changed TOGETHER (a consistent pair of another release)", lambda: check_launches(
            mutate(mutate(cell, r"^S26REF_TAG = 'digest-[0-9a-f]{12}'$", "S26REF_TAG = 'digest-" + "0" * 12 + "'"),
                   r"^S26REF_REPO_DIGEST = '[0-9a-f]{64}'$", "S26REF_REPO_DIGEST = '" + "0" * 64 + "'"), controls, selected),
         "is not the S26 release's"),
        ("the s36 tag is not its digest's prefix", lambda: check_launches(
            mutate(cell, r"^S36REF_TAG = 'digest-[0-9a-f]{12}'$", "S36REF_TAG = 'digest-000000000000'"), controls, selected),
         "is not 'digest-' + the first 12 hex"),
        ("the s36 tag and digest changed TOGETHER (a consistent pair of another release)", lambda: check_launches(
            mutate(mutate(cell, r"^S36REF_TAG = 'digest-[0-9a-f]{12}'$", "S36REF_TAG = 'digest-" + "0" * 12 + "'"),
                   r"^S36REF_REPO_DIGEST = '[0-9a-f]{64}'$", "S36REF_REPO_DIGEST = '" + "0" * 64 + "'"), controls, selected),
         "is not the S36 release's"),
        ("the s37 tag is not its digest's prefix", lambda: check_launches(
            mutate(cell, r"^S37REF_TAG = 'digest-[0-9a-f]{12}'$", "S37REF_TAG = 'digest-000000000000'"), controls, selected),
         "is not 'digest-' + the first 12 hex"),
        ("the s37 tag and digest changed TOGETHER (a consistent pair of another release)", lambda: check_launches(
            mutate(mutate(cell, r"^S37REF_TAG = 'digest-[0-9a-f]{12}'$", "S37REF_TAG = 'digest-" + "0" * 12 + "'"),
                   r"^S37REF_REPO_DIGEST = '[0-9a-f]{64}'$", "S37REF_REPO_DIGEST = '" + "0" * 64 + "'"), controls, selected),
         "is not the S37 release's"),
        ("the S37REF pin carries an EXPECTED_TAG (the release re-pin would move the reference arm onto the S40 release, and the gate would compare the S40 build with itself)", lambda: check_launches(
            mutate(cell, r"^S37REF_TAG = .*$", "S37REF_TAG = 'digest-2d2108224161'\nEXPECTED_TAG = 'digest-2d2108224161'"), controls, selected), "can reach it"),
        ("a second EXPECTED_TAG pin (the release re-pin would find two, or reach the shipped arm's pin)", lambda: check_launches(
            mutate(cell, r"^S36REF_TAG = .*$", "S36REF_TAG = 'digest-432d150d213f'\nEXPECTED_TAG = 'digest-432d150d213f'"), controls, selected), "can reach it"),
        ("a launch names a child the controls do not define", lambda: check_launches(
            cell, _controls_without(controls, "W86_N1"), selected), "not child_ids in mainCaseControls.json"),
        ("a launch the entry does not have", lambda: check_launches(
            _replace_all(cell, '2: ("W86_N1", 166.0)}', '2: ("W86_N1", 166.0), 12: ("W86_N1", 0.5)}', 1), controls, selected), "are not 1.."),
        ("a child is run twice (BATCH 111 with a launch 11 that repeats W86_N1)", lambda: check_launches(
            _replace_all(cell, '2: ("W86_N1", 166.0)}', '2: ("W86_N1", 166.0), 11: ("W86_N1", 0.5)}', 1), controls, selected), "do not partition the batch"),
        ("BATCH 111 loses launch 2's LAUNCHES row but keeps launch 12 (the number is no gap)", lambda: check_launches(
            _replace_all(cell, '2: ("W86_N1", 166.0)}', '12: ("W86_N1", 166.0)}', 1), controls, selected), "are not 1.."),
        ("BATCH 111 reuses retired launch 4 (a returned launch's number is never reused)", lambda: check_launches(
            _replace_all(cell, '2: ("W86_N1", 166.0)}', '2: ("W86_N1", 166.0), 4: ("W86_N1", 0.5)}', 1), controls, selected), "RETIRED_LAUNCHES"),
        ("the default launch is 2", lambda: check_launches(
            mutate(cell, r"^LAUNCH = 1$", "LAUNCH = 2"), controls, selected), "must be LAUNCH = 1"),
        ("the shipped notebook restarts", lambda: check_launches(
            mutate(cell, r"^RESTART_FROM = ''$", "RESTART_FROM = '/content/drive/x.tar.gz'"), controls, selected), "must be a cold start"),
        ("the notebook stops appending --restart-from after launch_plan", lambda: check_launches(
            _replace_all(cell, RESTART_ASSEMBLY, "[]", 1), controls, selected), "no longer appends the restart flag"),
    ]
    seen = []
    for label, run, why in cases:
        try:
            run()
        except LaunchError as error:
            if why not in str(error):
                raise AssertionError(f"{label}: refused for the WRONG reason: {error}")
            seen.append((label, str(error)))       # the WHOLE message: a fixed cut drifts as the batch tuples grow
            continue
        raise AssertionError(f"{label}: ACCEPTED; it must be refused")
    return seen


def _controls_without(controls: Path, child_id: str) -> Path:
    """A scratch copy of the controls with one child removed (the file is deleted at exit)."""
    import atexit
    import os
    import tempfile
    data = json.loads(controls.read_text())
    kept = [c for c in data["children"] if c.get("child_id") != child_id]
    if len(kept) != len(data["children"]) - 1:
        raise AssertionError(f"self-test: {child_id} is not a child of the controls")
    data["children"] = kept
    handle, name = tempfile.mkstemp(prefix="controls-without-", suffix=".json")
    with os.fdopen(handle, "w") as out:
        out.write(json.dumps(data))
    atexit.register(lambda: os.path.exists(name) and os.unlink(name))
    return Path(name)


def _ax_steady(controls: Path) -> dict:
    """AX_STEADY's steady block as the controls hold it (a negative changes one key of it)."""
    return next(c for c in json.loads(controls.read_text())["children"] if c.get("child_id") == "AX_STEADY")["steady"]


def _controls_with_ax_clot(controls: Path) -> Path:
    """A scratch copy of the controls with a SECOND ax_ret child (a copy of AX_STEADY with ax_role gate, the way a release-2 role would be added)."""
    import atexit
    import os
    import tempfile
    data = json.loads(controls.read_text())
    src = next(c for c in data["children"] if c.get("child_id") == "AX_STEADY")
    data["children"].append(dict(src, child_id="AX_GATE_NEG", ax_role="gate"))
    handle, name = tempfile.mkstemp(prefix="controls-axclot-", suffix=".json")
    with os.fdopen(handle, "w") as out:
        out.write(json.dumps(data))
    atexit.register(lambda: os.path.exists(name) and os.unlink(name))
    return Path(name)


def _controls_edit_child(controls: Path, child_id: str, **edits) -> Path:
    """A scratch copy of the controls with fields of one child changed (deleted at exit)."""
    import atexit
    import os
    import tempfile
    data = json.loads(controls.read_text())
    hit = [c for c in data["children"] if c.get("child_id") == child_id]
    if len(hit) != 1:
        raise AssertionError(f"self-test: {child_id} is not exactly one child of the controls")
    hit[0].update({k: v for k, v in edits.items() if v is not Ellipsis})
    for k in [k for k, v in edits.items() if v is Ellipsis]:      # Ellipsis deletes the key
        hit[0].pop(k)
    handle, name = tempfile.mkstemp(prefix="controls-edit-", suffix=".json")
    with os.fdopen(handle, "w") as out:
        out.write(json.dumps(data))
    atexit.register(lambda: os.path.exists(name) and os.unlink(name))
    return Path(name)


def _controls_with_child(controls: Path, new_id: str) -> Path:
    """A scratch copy of the controls with one extra child (a copy of the first, under `new_id`); deleted at exit."""
    import atexit
    import os
    import tempfile
    data = json.loads(controls.read_text())
    clone = dict(next(c for c in data["children"] if c.get("child_id")))
    clone["child_id"] = new_id
    data["children"].append(clone)
    handle, name = tempfile.mkstemp(prefix="controls-with-", suffix=".json")
    with os.fdopen(handle, "w") as out:
        out.write(json.dumps(data))
    atexit.register(lambda: os.path.exists(name) and os.unlink(name))
    return Path(name)


def check_default_batch(text: str, staged: tuple = STAGED) -> tuple:
    """Rule 1 with STAGED entries. `BATCH` must name the NEWEST entry that is not staged, and must not name a staged one: a staged batch (BATCH 81, the plug chains) is in BATCHES so that its launches are built and
    checked, but a package built from this notebook must not start it. Returns (selected, batches); raises LaunchError."""
    selected, batches = parse(text)
    if not batches:
        raise LaunchError("BATCHES is empty")
    if selected in staged:
        raise LaunchError(f"BATCH = {selected} is STAGED {tuple(staged)!r}: it is not the default until its predecessor has returned READY (design section 5); "
                          f"set BATCH = {max((b for b in batches if b not in staged), default=None)} or release the staging deliberately (STAGED here and STAGED_BATCHES in the notebook, in the same edit)")
    unstaged = [b for b in batches if b not in staged]
    newest = max(unstaged) if unstaged else None
    if selected != newest:
        raise LaunchError(f"BATCH = {selected} but the newest entry that is not staged is {newest} ({batches.get(newest)!r}). The build re-pins EXPECTED_SHA and does NOT touch BATCH, so this package would "
                          f"download correctly and then run batch {selected} instead. Set BATCH = {newest}, or remove the {newest} entry if it is not meant to run.")
    return selected, batches


def fn_launch73(cell: str, launch: int, controls: Path, concurrency: int = 2, batch: int = 73) -> None:
    """The notebook's own launch_plan for a ONE_SESSION batch (73, or 74 / 75 with batch=74 / batch=75) at a launch / concurrency
    the decision forbids."""
    names = notebook_names(cell)
    fn = launch_functions(cell)
    try:
        fn["launch_plan"](batch, launch, names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"],
                          names["REFERENCE_LIBRARY_BY_LAUNCH"], concurrency, say=lambda _line: None)
    except ValueError as error:
        raise LaunchError(f"BATCH {batch}: the notebook refuses it: {error}")


def fn_launch_chain(cell: str, batch: int, launch: int, controls: Path, restart_from: str = "", concurrency: int = 1) -> None:
    """The notebook's own launch_plan for a chain batch (BATCH 81) at a launch / RESTART_FROM the decision forbids."""
    names = notebook_names(cell)
    fn = launch_functions(cell)
    one_core = {"batches": names["ONE_CORE_BATCHES"], "threads": names["ONE_CORE_MKL_THREADS"]}
    try:
        fn["launch_plan"](batch, launch, names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"],
                          names["REFERENCE_LIBRARY_BY_LAUNCH"], concurrency, say=lambda _line: None, one_core=one_core, restart_from=restart_from)
    except ValueError as error:
        raise LaunchError(f"BATCH {batch}: the notebook refuses it: {error}")


def fn_launch80(cell: str, launch: int, controls: Path, restart_from: str = "", concurrency: int = 1, batch: int = 80, seed_from: str = "", resume_from: str = "") -> None:
    """The notebook's own launch_plan for BATCH 80 (or, with batch=82 / 83, the confirming restart test and its corrected retest) at a launch / RESTART_FROM the decision forbids."""
    names = notebook_names(cell)
    fn = launch_functions(cell)
    one_core = {"batches": names["ONE_CORE_BATCHES"], "threads": names["ONE_CORE_MKL_THREADS"]}
    try:
        fn["launch_plan"](batch, launch, names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"],
                          names["REFERENCE_LIBRARY_BY_LAUNCH"], concurrency, say=lambda _line: None, one_core=one_core, restart_from=restart_from, seed_from=seed_from, resume_from=resume_from)
    except ValueError as error:
        raise LaunchError(f"BATCH {batch}: the notebook refuses it: {error}")


def main() -> int:
    if "--self-test" in sys.argv[1:]:
        try:
            for label, line in negatives(launch_cell(), CONTROLS, _live_literal(launch_cell(), "BATCH")[1]):
                print(f"   refused: {label} -> {line}")
        except (LaunchError, AssertionError) as error:
            fail(f"self-test: {error}")
        print("notebook batch selector self-test OK")
        return 0
    text = source_of(NOTEBOOK)
    try:
        selected, batches = check_default_batch(text)
    except LaunchError as error:
        fail(str(error))
    known = {
        c["child_id"]
        for c in json.loads(CONTROLS.read_text())["children"]
        if c.get("child_id")
    }

    # 1. The selector must point at the newest entry that is not STAGED (check_default_batch, above).

    # 2. Every child it names must actually exist, or --only silently matches
    #    nothing and the run returns an empty artefact that reads as success.
    missing = [c for c in batches[selected].split() if c not in known]
    if missing:
        fail(
            f"BATCH {selected} names {missing}, which are not child_ids in "
            f"mainCaseControls.json. `--only` would match nothing and the run "
            f"would return no children at all."
        )

    # 3. THE HOLE THIS CHECK CLOSES. Rules 1 and 2 compare the selector with
    #    the BATCHES mapping and the mapping with controls -- neither notices
    #    a child ADDED to controls that no batch names. On 2026-09-14 that
    #    shipped: em29_stage2_baseline was added, the package built, the
    #    notebook re-pinned to it, and BATCH still selected 28
    #    (em28_content_matched em27_content_s1) -- the run already on disk.
    #    Every rule above passed. The session would have downloaded the right
    #    package and reproduced an existing result.
    #
    #    A child may be legitimately unscheduled, so the escape hatch is an
    #    explicit `not_scheduled_because` on the child, not silence.
    children = json.loads(CONTROLS.read_text())["children"]
    covered = {name for v in batches.values() for name in v.split()}
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import active_set      # a child that a pending batch restarts from or is seeded by is not an orphan: it is in the closure (scripts/active_set.py)
    covered |= set(active_set.compute()["active"])
    orphans = [
        c["child_id"] for c in children
        if c.get("child_id")
        and c["child_id"] not in covered
        and not str(c.get("not_scheduled_because", "")).strip()
    ]
    if orphans:
        fail(
            f"{orphans} are defined in mainCaseControls.json and named by no "
            f"BATCHES entry, so no notebook run can reach them. Add a batch "
            f"(and point BATCH at it), or give each child a "
            f"`not_scheduled_because` saying why it is defined but not run."
        )

    # 4. EACH LAUNCH's exact command (the BATCH 72 split, 2026-10-08).
    try:
        records = check_launches(launch_cell(), CONTROLS, selected)
    except LaunchError as error:
        fail(str(error))
    for r in records:
        print(f"  BATCH {r['batch']} launch {r['launch']}{' (as a restarted session)' if r.get('variant') == 'restart' else ''}: {len(r['children'])} child(ren) {' '.join(r['children'])}; "
              f"runner library flags passed: {r['library_passed'] or 'none'}")

    try:
        one_core_argv = check_one_core(launch_cell(), CONTROLS)
    except LaunchError as error:
        fail(str(error))
    for b, argv in sorted(one_core_argv.items()):
        print(f"  BATCH {b} (1-core runtime, synthetic entry): argv carries (no --mkl-cbwr) {' '.join(argv[argv.index('--mkl-threads'):argv.index('--mkl-threads') + 2])}")

    named = batches[selected].split()
    unscheduled = [
        c["child_id"] for c in children
        if c.get("child_id") and c["child_id"] not in covered
    ]
    print(
        f"notebook batch selector OK: BATCH = {selected} (newest not staged; staged {STAGED}), "
        f"{len(named)} child(ren), all present in controls; "
        f"{len(unscheduled)} child(ren) declared unscheduled"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
