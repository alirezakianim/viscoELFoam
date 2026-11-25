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
RUNNER = Path(__file__).resolve().parents[1] / (
    "cases/AM2020_planar_mural_detachment/scripts/run_main_case_colab.py"
)
# The arms the comparator scores bitwise (G23-0, scripts/s23_validation_compare.py ARMS "1" and "1p"):
# they must share ONE launch, i.e. one session and one host.
IDENTITY_PAIRS = {72: ("S23v_G4_r3", "S23v_G4_r3_S22")}
# A batch that is ONE session by decision (BATCH 73, the S23 production pair, Alireza 2026-10-08: "both 40 ms. both in one
# session with 2 concurrency"; BATCH 74, the D74 passive-field diagnostic, Alireza 2026-10-09: "Approve; run it alone"; BATCH 75, the
# re-run of that measurement on rev. 3.1, Alireza 2026-10-09: "Approve; rebuild and re-run (Recommended)"): its
# filter is exactly these children, it has no LAUNCHES entry and no reference library.
ONE_SESSION = {73: ("P73_G4_r3_40", "P73_G40_40"), 74: ("D74_refI",), 75: ("D75_refI",)}
# S25 BATCH 76 (the verification) is THREE sessions on the 1-core runtime, by decision (design 2026-10-10-S25-arteriole-bundle.md rev. 2.2 section 7 and 12.1; case-engineer report 15): the
# children of each launch IN THE ORDER THEY RUN, which is the generator's matrix order (Allrun runs a launch's children in matrix order, never in the order BATCHES names them; dry_run
# launch_filters_generate asserts the built order for these batches). Launch 1 holds the baseline arm (solver_library baseline), the only launch that clones a reference library.
ONE_CORE_SESSIONS = {76: {1: ("B76_OFF_A",), 2: ("B76_OFF_B",),
                          3: ("RT_P73_A", "RT_P73_B", "RT_5a_A", "RT_5a_B", "S25_5a_tan", "S25_5a_tan_half")},
                   # S25.1 BATCH 78 (design 2026-10-13-S25.1 section C(d) and D): ONE session, sequential, both arms of every pair in it, the children in the generator's matrix order (the order they run in);
                   # its one launch holds B78_OFF_A (solver_library baseline), so it clones the baseline library. No LAUNCHES entry (ONE_CORE_ONE_SESSION below).
                   78: {1: ("B78_OFF_A", "B78_OFF_B", "B78_CTL_1", "B78_CTL_2", "B78_RT_5a_A", "B78_RT_5a_B")},
                   # BATCH 79, the Y-bifurcation geometry gate (design 2026-10-14-case-y-bifurcation-gate.md rev. 2.2): ONE session, ONE child, on the S25.1 build itself (no reference library).
                   79: {1: ("B79_Y_GATE",)},
                   # BATCH 80, the symmetric Y (design 2026-10-14-case-symmetric-y-plug.md rev. 2.1 section 5): TWO launches. Launch 1 = the two flow gates, RT_A and RT_B's leg 1 (the generator's matrix order: the series
                   # s25_ys794, s25_ys850, then s25_ys794_plug); launch 2 = RT_B's leg 2 alone, a second runner invocation with --restart-from (RESTART_LAUNCHES). No reference library in either.
                   80: {1: ("Y80_YS794_FLOW", "Y80_YS850_FLOW", "Y80_RT_A", "Y80_RT_B"), 2: ("Y80_RT_B",)},
                   # BATCH 81, the plug chains (design 2026-10-14-case-symmetric-y-plug.md rev. 2.1 section 5; STAGED): TWO launches, ONE CHAIN EACH (launch 1 the YS794 chain, launch 2 the YS850 chain), each its own Colab runtime
                   # on the 1-core runtime, no reference library; each launch is run once per SESSION of its chain, cold for session 1 and restarted (RESTART_FROM) for every later one (RESTART_OPTIONAL).
                   81: {1: ("Y81_YS794_PLUG",), 2: ("Y81_YS850_PLUG",)},
                   # BATCH 82, the confirming restart test (docket 20261015-0757-20261015-b80-rt-restart DECISIONS 2026-10-15; case-engineer 33): TWO launches of ONE child on the 1-core runtime, no reference library.
                   # Launch 1 = Y80_RT86_B leg 1 (cold, stops after step 86); launch 2 = its leg 2, a second runner invocation with --restart-from (RESTART_LAUNCHES), stops after step 105.
                   82: {1: ("Y80_RT86_B",), 2: ("Y80_RT86_B",)},
                   # BATCH 83, the corrected restart retest (docket 20261013-2314 DECISIONS 2026-10-16; case-engineer 36): TWO launches, NO new child, no reference library. Launch 1 = the continuous arm Y80_RT_A AND Y80_RT86_B leg 1 in ONE session
                   # (one CPU by construction; SESSION_SHARERS below), in the generator's matrix order (Y80_RT86_B before Y80_RT_A: child_id sorts '8' < '_' in their series); launch 2 = Y80_RT86_B leg 2 (RESTART_LAUNCHES), stops after step 105.
                   83: {1: ("Y80_RT86_B", "Y80_RT_A"), 2: ("Y80_RT86_B",)},
                   # BATCH 84, the S26 smoke (design 2026-10-17-S26 rev. 2.1 section 5; CE ruling 2026-10-17): TWO cold launches on the 1-core runtime, no reference library. Launch 1 = the 5a arm B, the
                   # restart pairs, the do-nothing child and the Y81 arm (4.3 h); launch 2 = the 5a arm C alone (6.9 h).
                   84: {1: ("S26_5a_B", "S26_RT_5a_A", "S26_RT_5a_B", "S26_RT_5a_INJ", "S26_DN_B79", "S26_Y81_FULL", "S26_Y81_HALF"), 2: ("S26_5a_C",)},
                   # BATCH 85 (the S26.1 smoke on the saddle) is RETIRED 2026-10-19: its S261_* children left the live controls, so it has no session list here (RETIRED below; the notebook's RETIRED_BATCHES refuses it).
                   # BATCH 86, the wide clot in the Murray-law Y without friction (design 2026-10-18-case-y-wide-clot-nofriction rev. 2 + amendment 2.1; DECISIONS R8; case-engineer 12): THREE launches on the 1-core runtime, no reference library, in the generator's
                   # matrix order. Launch 1 = the clot-free gates and the dry runs (cold only); launch 3 = the W_281 chain and launch 6 = the W_281_SOFT chain (RESTART_OPTIONAL: session 1 cold, every later session restarted from the previous tarball);
                   # launch 3 starts ONLY AFTER THE CE READS LAUNCH 1 AND THE PROBE, launch 6 ONLY AFTER THE PROBE PASSES AND THE CE HAS READ IT, and W_281 session 2 only after the CE scores its session 1 (R8, A4). check_wide_batch derives the gate / dry-run / chain split from the controls.
                   # LAUNCHES 2 AND 5 (W_35, W_RS_35) were REMOVED 2026-10-21 (design 2026-10-21-case-w281-soft.md C1) and their numbers are never reused: RETIRED_LAUNCHES below.
                   86: {1: ("W_GATE_35", "W_GATE_281", "W_DRY_35", "W_DRY_281"), 3: ("W_281",),
                        # S28 R5 (design 2026-10-21-S28-torn-bound.md amendment 2.1 R5/R9; case-engineer S2): launch 4 is the 50-step RESTART PROBE (PROBE_LAUNCHES below), W_RS_281,
                        # restarted from the S27 cold run's tarball; launches 3 and 6 (the COLD plan-(A) runs) start only after it passes and is read.
                        4: ("W_RS_281",), 6: ("W_281_SOFT",)},
                   # BATCH 87, the clinically sized clot at the Murray-law Y (design 2026-11-09-case-y-mm-clot.md rev. 2 + Amendment 2.1; case-engineer 11): TWO launches on the 1-core runtime, no reference library, in the generator's matrix
                   # order. Launch 1 = MM_STEADY then MM_GATE (cold only; MM_GATE starts from MM_STEADY's field inside the launch); launch 2 = the MM_LT chain (RESTART_OPTIONAL and SEED_LAUNCHES: session 1 seeded from launch 1's tarball, every later
                   # session restarted from the previous one), ONLY AFTER /debug-run SAYS READY ON LAUNCH 1.
                   87: {1: ("MM_STEADY", "MM_GATE"), 2: ("MM_LT",)},
                   # BATCH 88, the stiff clot (G0 29.3 kPa) at the measured-angle Y (design 2026-11-12-case-y-mca-stiff-clot.md + Amendment 1; case-engineer 05/07): BATCH 87's two launches. Launch 1 = MCA_STEADY then MCA_GATE (cold only);
                   # launch 2 = the MCA_S29 chain (RESTART_OPTIONAL and SEED_LAUNCHES: session 1 seeded from launch 1's tarball, every later session restarted), ONLY AFTER /debug-run SAYS READY ON LAUNCH 1.
                   88: {1: ("MCA_STEADY", "MCA_GATE"), 2: ("MCA_S29",), 3: ("MCA_NT",)},      # launch 3 (S33 fixes release, DECISIONS D1): the no-tearing clot, a chain like launch 2
                   # BATCH 89, the 29.3 kPa clot at the unequal-daughter Y (design 2026-11-12-case-y-mcu-unequal-daughters.md + Amendment 1): BATCH 88's two launches. Launch 1 = MCU_STEADY then MCU_GATE (cold only);
                   # launch 2 = the MCU_S29 chain (RESTART_OPTIONAL and SEED_LAUNCHES), ONLY AFTER /debug-run SAYS READY ON LAUNCH 1 and MCA_S29 has been scored.
                   89: {1: ("MCU_STEADY", "MCU_GATE"), 2: ("MCU_S29",)},
                   # BATCH 90, the S32 restart probes (design 2026-11-16-S32-conservative-network-force.md section 7.1; docket research/investigations/20261116-2150-case-s32-restart-probes/): TWO launches, each ONE restart probe child (PROBE_LAUNCHES), each its own Colab runtime,
                   # RESTART_FROM = the old MCA_S29 session 1's tarball; no cold launch at all.
                   90: {1: ("MCA_RS_A",), 2: ("MCA_RS_B",)},
                   # BATCH 91, the flat-fork tip-tear series (design 2026-11-19-case-fork-tip-tear.md rev. 3; docket research/investigations/20261119-1411-case-fork-tip-tear/): FOUR launches, ONE child each (2 x 4.32 GiB is over the 8 GiB launch cap), every launch a SEEDED chain
                   # (RESTART_OPTIONAL and SEED_LAUNCHES: session 1 seeded from the OLD gate tarball, a later session restarted); launch order = launch number: 1 = A (MCA_S29), 2 = D, 3 = B, 4 = C (held until A, B, D are read). No reference library.
                   91: {1: ("MCA_S29",), 2: ("MCA_TT_S36_R18",), 3: ("MCA_TT_S29_R18",), 4: ("MCA_TT_S36_R155",)},
                   # BATCH 92, the fixed-dt WARM-UP of the held MCA_NT clot, FD_W alone (design 2026-11-19-probe-held-clot-fixed-dt.md rev. 3; docket research/investigations/20261119-1808-b88l3-mca-nt-stall/): ONE launch, ONE child
                   # (PROBE_LAUNCHES: REQUIRES RESTART_FROM): FD_W restarts the S33 tarball. Rev. 2 ran FD_8 / FD_7 / FD_6 in this launch as sibling restarts of FD_W's stop write; they are BATCH 94 now.
                   92: {1: ("FD_W",)},
                   # BATCH 93, the round vessel's geometry gate, release 1 (design 2026-11-19-case-ax-retention.md rev. 3; docket research/investigations/20261119-1410-case-ax-retention/): ONE launch, ONE child on the STOCK solver,
                   # a COLD start (no chain, no seed, no probe). The child list is derived from the controls by check_ax_batch; every clot child of the series is refused by the generator (AX_ROLES_ADMITTED) and is not in it.
                   93: {1: ("AX_STEADY",)},
                   # BATCH 94, the fixed-dt probe on FD_W's returned write (design 2026-11-19-probe-held-clot-fixed-dt.md rev. 3; docket research/investigations/20261121-0135-b91-b92-s34-first-return/, DECISIONS D5/D6): ONE launch, ONE session at CONCURRENCY 1,
                   # THREE children in the generator's matrix order (PROBE_LAUNCHES: REQUIRES RESTART_FROM): FD_8, FD_7, FD_6, each a TARBALL restart of FD_W's index-3948 write of run 20261120-205355 (no sibling, no warm-up in the launch).
                   94: {1: ("FD_8", "FD_7", "FD_6")}}
# SESSION_SHARERS: two children that MUST run in the SAME cold launch (one Colab session, hence one CPU by construction): BATCH 83's continuous arm and the restarted arm's leg 1 (BATCH 82 was VOID because leg 1 ran on an AMD EPYC and
# the continuous arm, run in another session, on an Intel Xeon). Each must be in exactly one cold launch, the same one; a restart launch is not a cold launch.
SESSION_SHARERS = {83: ("Y80_RT_A", "Y80_RT86_B")}
ONE_CORE_ONE_SESSION = (78, 79)
ONE_CORE_LIBRARY_LAUNCHES = {76: {1: ["baseline"], 2: [], 3: []}, 78: {1: ["baseline"]}, 79: {1: []}, 80: {1: [], 2: []}, 81: {1: [], 2: []}, 82: {1: [], 2: []}, 83: {1: [], 2: []}, 84: {1: [], 2: []}, 86: {1: [], 3: [], 4: [], 6: []}, 87: {1: [], 2: []}, 88: {1: [], 2: [], 3: []}, 89: {1: [], 2: []}, 90: {1: [], 2: []}, 91: {1: [], 2: [], 3: [], 4: []}, 92: {1: []}, 93: {1: []}, 94: {1: []}, 95: {1: [], 2: ["s36"], 3: ["s36"]}}
# A launch that IS a restart (the runner's --restart-from, RESTART_FROM in the notebook): its children are children of an EARLIER launch of the same batch, so it is exempt from "the launches partition the batch".
# The notebook's own RESTART_LAUNCHES (inside the launch_plan block, where launch_plan reads it) must be this dict.
RESTART_LAUNCHES = {80: (2,), 82: (2,), 83: (2,)}
# RETIRED_LAUNCHES: launch numbers that left a batch and are NEVER reused, so that the numbers recorded in the runs and the decisions keep their meaning (BATCH 86: launches 2 and 5, W_35 and W_RS_35, removed from the
# controls 2026-10-21, design 2026-10-21-case-w281-soft.md C1). The launches of such a batch are 1..max less these; a retired number in LAUNCHES, or a gap that is not declared, is refused.
RETIRED_LAUNCHES = {86: (2, 5)}
# S28 R5, PROBE_LAUNCHES: the launches that are a RESTART PROBE (BATCH 86 launch 4). Unlike RESTART_LAUNCHES their children are NEW children of the batch (they partition it) that restart ANOTHER session's tarball (the S27 cold run's) for 50 steps;
# launch_plan REFUSES them cold (RESTART_FROM empty), and the printed lines must carry the numbers the CONTROLS derive (the source child, the restart index, the stop step) and the order "launches 3 and 6 only after the probe passes".
# The notebook's own PROBE_LAUNCHES (inside the launch_plan block) must be this dict.
PROBE_LAUNCHES = {86: (4,), 90: (1, 2), 92: (1,), 94: (1,), 95: (1, 2), 96: (1, 2, 3, 4)}
# STAGED batches (BATCH 81): built into the notebook's BATCHES but NOT selectable as the default. `BATCH` must name the newest entry that is NOT staged, and no staged batch may be the default; a staged batch is packaged
# only after the batch before it has returned READY (design section 5), so a package built from this notebook cannot start it. The notebook's own STAGED_BATCHES literal must be this tuple (a notebook that empties it
# would let the newest entry be selected silently, or leave BATCH = 83 refused as stale).
STAGED = (81,)
# RESTART_OPTIONAL: the launches of a CHAIN of sessions: each is run once per session, cold (RESTART_FROM empty) for session 1 and restarted for every later one; launch_plan accepts both. The notebook's own
# RESTART_OPTIONAL (inside the launch_plan block) must be this dict. A launch here is NOT a RESTART_LAUNCH (those are children of an EARLIER launch).
RESTART_OPTIONAL = {81: (1, 2), 86: (3, 6), 87: (2,), 88: (2, 3), 89: (2,), 91: (1, 2, 3, 4)}
# SEED_LAUNCHES (Y_MM, BATCH 87): the launches whose FIRST session is a SEEDED cold start (the runner's --seed-from; SEED_FROM in the notebook): launch_plan needs exactly one of SEED_FROM / RESTART_FROM there and refuses SEED_FROM elsewhere.
# The notebook's own SEED_LAUNCHES (inside the launch_plan block) must be this dict.
SEED_LAUNCHES = {87: (2,), 88: (2, 3), 89: (2,), 91: (1, 2, 3, 4), 95: (3,)}
# RETIRED: the batches whose children left the live controls (BATCH 85, the S26.1 smoke: its S261_* children were removed, DECISIONS 2026-10-19). The notebook's RETIRED_BATCHES must name exactly these; the children are DERIVED from the notebook's own
# BATCHES entry (not spelt here), and none may be in the controls; a retired batch is in no live table and launch_plan refuses it.
RETIRED = (85,)
AX_BATCH = 93          # the round vessel's geometry gate, release 1: ONE cold launch of the controls' ax_ret children (the steady child only), derived from the controls (check_ax_batch)
FD_WARM_BATCH = 92     # the fixed-dt warm-up of the held MCA_NT clot: ONE launch of FD_W alone, derived from the controls (check_fd_probe)
FD_PROBE_BATCH = 94    # the fixed-dt probe on FD_W's returned write: ONE launch of the three readers (tarball restarts), derived from the controls (check_fd_probe)
LATE_SLIDE_BATCH = 96   # the late-slide probe: four launches (gate pair; CTRL37 + A_FT0 after the gate; B_TV2; CTRL36 on s36), derived from the controls (check_late_slide)
S37_BATCH = 95         # S37 run 1: three launches (fixed-step readers; free-step arms; seeded start-up pair), derived from the controls (check_s37_run1)
S32_PROBE_BATCH = 90   # the S32 restart probes: two launches, one probe child each, derived from the controls (check_s32_probes)
WIDE_BATCH = 86      # the wide clot in the Y without friction: its gate / dry-run / chain split is derived from the controls (check_wide_batch)
WIDE_CHAIN_LAUNCHES = (3, 6)      # the production chains in the controls' order of modulus (W_281, then its 10x softer child W_281_SOFT); the probe is launch 4
RESTART_ASSEMBLY = "(['--restart-from', RESTART_FROM] if RESTART_FROM else [])"      # how the notebook appends the flag after launch_plan; the restarted builds below mirror it
FAKE_RESTART = "/content/drive/MyDrive/launch1/20261120-205849-am2020-main-case/case-after-run-FAKE.tar.gz"      # names fork run D's run id: BATCH 96 refuses a RESTART_FROM that does not
FAKE_SEED = "/content/drive/MyDrive/launch1/case-after-run-FAKE-GATE.tar.gz"      # Y_MM: the tarball of the session that ran MM_GATE, the seeded start of MM_LT (--seed-from)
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


NAMES = ("P2PRIME_TAG", "P2PRIME_REPO_DIGEST", "S22REF_TAG", "S22REF_REPO_DIGEST", "BASELINE_TAG", "BASELINE_REPO_DIGEST", "S26REF_TAG", "S26REF_REPO_DIGEST", "S36REF_TAG", "S36REF_REPO_DIGEST", "BATCHES", "LAUNCHES", "LAUNCH",
         "LAUNCH_CONCURRENCY", "CONCURRENCY", "REFERENCE_LIBRARY_BY_BATCH", "REFERENCE_LIBRARY_BY_LAUNCH",
         "ONE_CORE_BATCHES", "ONE_CORE_MKL_THREADS", "RESTART_FROM", "STAGED_BATCHES")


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
        for pin in ('reference_args = {"p2prime": args.p2prime_solver, "s22": args.s22_solver, "baseline": args.baseline_solver, "s26": args.s26_solver, "s36": args.s36_solver}',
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
        ns["check_reference_libraries"](needed, {"p2prime": args.p2prime_solver, "s22": args.s22_solver, "baseline": args.baseline_solver, "s26": args.s26_solver, "s36": args.s36_solver})
    except RuntimeError as error:
        raise LaunchError(f"the runner would refuse this argv at the start of the session: {error}")
    return args


def gate_file(content: str | None) -> str | None:
    """A fresh gate exit file holding `content` (None: a path that does not exist) for BATCH 96 launch 2; every other launch ignores it."""
    import tempfile
    d = Path(tempfile.mkdtemp(prefix="slide-gate-"))
    if content is not None:
        (d / "gate_exit.txt").write_text(content)
    return str(d / "gate_exit.txt")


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
    if fn.get("RESTART_LAUNCHES") != RESTART_LAUNCHES:
        raise LaunchError(f"the notebook's RESTART_LAUNCHES {fn.get('RESTART_LAUNCHES')!r} is not the selector's {RESTART_LAUNCHES!r}: a restart launch would be checked as a cold start (or the reverse)")
    if tuple(names["STAGED_BATCHES"]) != STAGED:
        raise LaunchError(f"the notebook's STAGED_BATCHES {tuple(names['STAGED_BATCHES'])!r} is not the selector's STAGED {STAGED!r}: a staged batch could be selected as the default, or an unstaged one held back")
    if fn.get("RESTART_OPTIONAL") != RESTART_OPTIONAL:
        raise LaunchError(f"the notebook's RESTART_OPTIONAL {fn.get('RESTART_OPTIONAL')!r} is not the selector's {RESTART_OPTIONAL!r}: a chain launch would be refused a RESTART_FROM, or accept none")
    if fn.get("SEED_LAUNCHES") != SEED_LAUNCHES:
        raise LaunchError(f"the notebook's SEED_LAUNCHES {fn.get('SEED_LAUNCHES')!r} is not the selector's {SEED_LAUNCHES!r}: a seeded start (MM_LT from the gate) would be run unseeded, or refused its seed")
    if fn.get("PROBE_LAUNCHES") != PROBE_LAUNCHES:
        raise LaunchError(f"the notebook's PROBE_LAUNCHES {fn.get('PROBE_LAUNCHES')!r} is not the selector's {PROBE_LAUNCHES!r}: a restart probe would be run cold, or a cold launch refused a RESTART_FROM")
    known_ids = known
    retired_nb = fn.get("RETIRED_BATCHES")
    if not isinstance(retired_nb, dict) or tuple(sorted(retired_nb)) != RETIRED:
        raise LaunchError(f"the notebook's RETIRED_BATCHES {sorted(retired_nb) if isinstance(retired_nb, dict) else retired_nb!r} is not the selector's RETIRED {RETIRED!r}: a retired batch could be launched, or a live one refused")
    for _b in RETIRED:
        if _b not in batches:
            raise LaunchError(f"BATCH {_b} is RETIRED but the notebook has no BATCHES entry for it (the entry stays as the record)")
        _kids = batches[_b][0].split()
        _live = [c for c in _kids if c in known_ids]
        if _live:
            raise LaunchError(f"BATCH {_b} is RETIRED but {_live} are live children in the controls: retire the batch's entry or its children, not half")
        _where = [n for n, tbl in (("LAUNCHES", launches), ("REFERENCE_LIBRARY_BY_BATCH", by_batch), ("ONE_CORE_BATCHES", names["ONE_CORE_BATCHES"]), ("LAUNCH_CONCURRENCY", names["LAUNCH_CONCURRENCY"]),
                                  ("REFERENCE_LIBRARY_BY_LAUNCH", [k[0] for k in by_launch])) if _b in tbl]
        if _where or _b in ONE_CORE_SESSIONS:
            raise LaunchError(f"BATCH {_b} is RETIRED but is still in {_where + (['the selector ONE_CORE_SESSIONS'] if _b in ONE_CORE_SESSIONS else [])}")
        try:
            fn["launch_plan"](_b, 1, batches, launches, by_batch, by_launch, 1, say=lambda _l: None, one_core=one_core, restart_from="")
        except ValueError as error:
            if "RETIRED" not in str(error):
                raise LaunchError(f"retired BATCH {_b}: launch_plan refused it for another reason ({error}); it must say RETIRED")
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
    _s36_lines = [ln for ln in cell.splitlines() if ln.startswith(("S36REF_REPO_DIGEST = ", "S36REF_TAG = "))]
    if len(_s36_lines) != 2 or any(re.search(pat, ln) for pat in _repin for ln in _s36_lines) or any(len(re.findall(pat, cell)) != 1 for pat in _repin):
        raise LaunchError("the S36REF pin is spelt so that the release build's EXPECTED_REPO_DIGEST / EXPECTED_TAG re-pin can reach it (or the notebook no longer has exactly one of each): the shipped arm would move onto the release being built")
    for _b in [b_ for b_, v_ in by_batch.items() if v_[0] == "s36"]:
        if tuple(by_batch[_b][:3]) != ("s36", names["S36REF_TAG"], names["S36REF_REPO_DIGEST"]):
            raise LaunchError(f"REFERENCE_LIBRARY_BY_BATCH[{_b}] must be the s36 library at S36REF_TAG / S36REF_REPO_DIGEST; it is {by_batch.get(_b)!r}")
    for _b in ONE_CORE_ONE_SESSION:
        if _b in launches:
            raise LaunchError(f"BATCH {_b} is ONE session (both arms of every pair share it) and must have no LAUNCHES entry; it has {sorted(launches[_b])}")
    # the newest entry is always checked, even while BATCH still selects an older one (BATCH 73 is built before it is the default)
    strict = sorted({b for b in by_batch} | ({selected} if selected is not None else set()) | {max(batches)}
                    | {b for b in ONE_SESSION if b in batches} | {b for b in ONE_CORE_SESSIONS if b in batches})   # every 1-core batch with a decided session list is checked, whichever BATCH selects
    for b, pair in ONE_SESSION.items():
        if b in launches:
            raise LaunchError(f"BATCH {b} is ONE session and must have no LAUNCHES entry; it has {sorted(launches[b])}")
        if b in batches and batches[b][0].split() != list(pair):
            raise LaunchError(f"BATCH {b} is ONE session of {list(pair)} (its decision); the notebook selects {batches[b][0].split()}")
    records, restarted = [], []
    gate_ok = gate_file("0\n")      # BATCH 96 launch 2 reads the gate's exit file: the exit-0 plan is the one recorded; check_late_slide_gate holds the other exits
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
                                         seed_from=FAKE_SEED if seeded else "", gate_exit_file=gate_ok)
            except ValueError as error:
                raise LaunchError(f"BATCH {b} launch {lnum}: the notebook refuses it: {error}")
            if not plan["only"].split():
                raise LaunchError(f"BATCH {b} launch {lnum} selects no child")
            unknown = [c for c in plan["only"].split() if c not in known]
            if unknown:
                raise LaunchError(f"BATCH {b} launch {lnum} names {unknown}, which are not child_ids in mainCaseControls.json")
            extra = fn["library_args"](plan["library"], FAKE_SOLVER) if plan["library"] else []
            argv = fn["runner_argv"]("/content/project/cases/AM2020_planar_mural_detachment/scripts/run_main_case_colab.py",
                                     "20261008-000000-am2020-main-case", FAKE_BASE + extra + plan["runner_args"], plan["only"])
            if seeded:
                try:
                    fn["launch_plan"](b, lnum, batches, launches, by_batch, by_launch, concurrency, say=lambda _l: None, one_core=one_core, restart_from="", seed_from="")
                except ValueError:
                    pass
                else:
                    raise LaunchError(f"BATCH {b} launch {lnum} is a SEEDED start (SEED_LAUNCHES) and launch_plan ACCEPTED it with SEED_FROM and RESTART_FROM both empty: MM_LT would start with no gate state")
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
            passed = [n for n, v in (("p2prime", args.p2prime_solver), ("s22", args.s22_solver), ("baseline", args.baseline_solver), ("s26", args.s26_solver), ("s36", args.s36_solver)) if v]
            records.append({"batch": b, "launch": lnum, "children": plan["only"].split(), "hours": plan["hours"],
                            "library_passed": passed, "argv": argv, "printed": lines, "variant": "probe" if probe else "cold"})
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
    check_wide_batch(records, controls, batches, launches)
    check_s32_probes(records, controls, batches, launches)
    check_fd_probe(records, controls, batches, launches)
    check_s37_run1(records, controls, batches, launches)
    check_late_slide(records, controls, batches, launches)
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


def _wide_kind(child: dict) -> str:
    """gate / dry / chain / probe, READ FROM THE CONTROLS (not from the child ids): a restart probe (S28 R5) names restart_source_child, a dry run carries stop_after_step, a gate has no clot (clot_override shape none), a production child is the rest."""
    if child.get("restart_source_child") is not None:
        return "probe"
    if child.get("stop_after_step") is not None:
        return "dry"
    if (child.get("clot_override") or {}).get("shape") == "none":
        return "gate"
    return "chain"


def check_wide_batch(records: list, controls: Path, batches: dict, launches: dict) -> None:
    """BATCH 86 (the wide clot in the Y without friction; design 2026-10-18 section 7, DECISIONS R8; design 2026-10-21-case-w281-soft.md). The split of its children into launches is DERIVED from the controls, not from the BATCH 86 session list alone:
    launch 1 holds exactly the series' gates and dry runs, in the controls' order; the chains are launches WIDE_CHAIN_LAUNCHES (3 = the stiffer child, 6 = the child with the lower modulus), one production child each; a chain launch's hours equal its
    child's wall budget. The printed lines must carry the orders of the CE: launch 3 starts only after launch 1 is read and the probe passes, launch 6 only after the probe passes and is read (and is re-priced), W_281 session 2 only after
    session 1 is scored (R8, A4), and every later session of the soft child likewise (A4s, A4s', A4s'')."""
    if WIDE_BATCH not in launches:
        return
    kids = {c["child_id"]: c for c in json.loads(controls.read_text())["children"] if c.get("child_id")}
    series = [i for i, c in kids.items() if c.get("series") == "s262_wideclot"]
    if set(batches[WIDE_BATCH][0].split()) != set(series):
        raise LaunchError(f"BATCH {WIDE_BATCH}: its BATCHES entry {batches[WIDE_BATCH][0].split()} is not the controls' s262_wideclot series {series}")
    gates_dry = [i for i in series if _wide_kind(kids[i]) in ("gate", "dry")]
    probes = sorted((i for i in series if _wide_kind(kids[i]) == "probe"), key=lambda i: kids[kids[i]["restart_source_child"]]["inlet_pressure_m2_s2"], reverse=True)
    chains = sorted((i for i in series if _wide_kind(kids[i]) == "chain"), key=lambda i: (-kids[i]["skeleton_law_coeffs"]["E1_pa"], kids[i]["inlet_pressure_m2_s2"], i))
    cold = {r["launch"]: r for r in records if r["batch"] == WIDE_BATCH and r.get("variant", "cold") == "cold"}
    wrong = [c for c in cold.get(1, {"children": []})["children"] if _wide_kind(kids[c]) in ("chain", "probe")]
    if wrong:
        raise LaunchError(f"BATCH {WIDE_BATCH} launch 1 names the production or probe child {wrong}: launch 1 holds only the gates and the dry runs")
    for lnum in WIDE_CHAIN_LAUNCHES:
        bad = [c for c in cold.get(lnum, {"children": []})["children"] if _wide_kind(kids[c]) != "chain"]
        if bad:
            raise LaunchError(f"BATCH {WIDE_BATCH} launch {lnum} names the {_wide_kind(kids[bad[0]])} child {bad}: the gates and the dry runs are launch 1, launches {list(WIDE_CHAIN_LAUNCHES)} are the production chains")
    if sorted(cold) != [1, *WIDE_CHAIN_LAUNCHES] or len(chains) != len(WIDE_CHAIN_LAUNCHES):
        raise LaunchError(f"BATCH {WIDE_BATCH}: launches {sorted(cold)} and chains {chains}; the decision is launches 1, {list(WIDE_CHAIN_LAUNCHES)} and {len(WIDE_CHAIN_LAUNCHES)} production children")
    if cold[1]["children"] != gates_dry:
        raise LaunchError(f"BATCH {WIDE_BATCH} launch 1 runs {cold[1]['children']}; the controls' gates and dry runs, in the controls' order, are {gates_dry}")
    for lnum, want in zip(WIDE_CHAIN_LAUNCHES, chains):
        got = cold[lnum]["children"]
        if got != [want]:
            raise LaunchError(f"BATCH {WIDE_BATCH} launch {lnum} runs {got}; it is the chain of {want} (launch {WIDE_CHAIN_LAUNCHES[0]} = the stiffer child E1 {kids[chains[0]]['skeleton_law_coeffs']['E1_pa']}, launch {WIDE_CHAIN_LAUNCHES[1]} = the softer E1 {kids[chains[1]]['skeleton_law_coeffs']['E1_pa']})")
        budget = kids[want]["wall_budget_h"]
        if abs(cold[lnum]["hours"] - budget) > 0.05:
            raise LaunchError(f"BATCH {WIDE_BATCH} launch {lnum}: hours {cold[lnum]['hours']} is not the child's wall_budget_h {budget} (a chain launch is priced at one session's budget)")
    text = lambda r: "\n".join(l for l in r["printed"] if not l.startswith("Batch "))     # the launch's OWN lines: the 'Batch 86: ... path = <the BATCHES description>' line repeats these phrases and would satisfy the check by itself
    if "START ONLY AFTER THE CE READS THIS ONE" not in text(cold[1]):
        raise LaunchError(f"BATCH {WIDE_BATCH} launch 1 does not say that launches {list(WIDE_CHAIN_LAUNCHES)} start only after the CE reads it: {cold[1]['printed']}")
    for r in (x for x in records if x["batch"] == WIDE_BATCH and x["launch"] in WIDE_CHAIN_LAUNCHES):
        if "ONLY AFTER THE CE READS LAUNCH 1" not in text(r):
            raise LaunchError(f"BATCH {WIDE_BATCH} launch {r['launch']} ({r.get('variant', 'cold')}) is not marked 'only after the CE reads launch 1': {r['printed']}")
    # S28 R5: launch 4 is the restart probe (PROBE_LAUNCHES). It is one probe child of the controls; every number it prints is DERIVED from the controls (the source child, the write's index, the stop step, the restart time and the S27 run whose
    # tarball is RESTART_FROM), and the cold chain launches must say that they start only after the probe passes.
    prb = {r["launch"]: r for r in records if r["batch"] == WIDE_BATCH and r.get("variant") == "probe"}
    if sorted(prb) != [4] or len(probes) != 1:
        raise LaunchError(f"BATCH {WIDE_BATCH}: restart-probe launches {sorted(prb)} and probe children {probes}; the decision is launch 4 and one probe child")
    for lnum, want in ((4, probes[0]),):
        r, k = prb[lnum], kids[want]
        src = kids[k["restart_source_child"]]
        if r["children"] != [want]:
            raise LaunchError(f"BATCH {WIDE_BATCH} launch {lnum} runs {r['children']}; it is the restart probe {want}")
        if k["stop_after_step"] != k["restart_source_index"] + k["restart_probe_steps"] or src.get("stop_after_step") is not None:
            raise LaunchError(f"BATCH {WIDE_BATCH}: {want}'s stop_after_step {k['stop_after_step']} is not restart_source_index {k['restart_source_index']} + restart_probe_steps {k['restart_probe_steps']} (or its source is a dry run)")
        run = re.search(r"\b(\d{8}-\d{6})\b", k["_every_number_and_its_source"]["restart_source_child"])
        ms = re.search(r"([0-9.]+) ms write", k["role"])
        if run is None or ms is None:
            raise LaunchError(f"BATCH {WIDE_BATCH}: {want}'s controls entry names no S27 run id / restart time in its source note / role")
        t = text(r)
        for needle in (f"the {want} RESTART PROBE", f"the case-after-run tarball of the S27 cold run {run.group(1)}", f"restarts {k['restart_source_child']} from its last full write at {ms.group(1)} ms (uniform/time index {k['restart_source_index']}",
                       f"stop_after_step {k['stop_after_step']}", f"LAUNCHES {WIDE_CHAIN_LAUNCHES[0]} AND {WIDE_CHAIN_LAUNCHES[1]} (the cold plan-(A) runs) START ONLY AFTER THE PROBE (LAUNCH {lnum}) PASSES AND THE CE HAS READ IT", "A FAILING PROBE STOPS S28", "tornMaxDeltaA"):
            if needle not in t:
                raise LaunchError(f"BATCH {WIDE_BATCH} launch {lnum} does not print {needle!r} (derived from the controls); it prints {r['printed']}")
        if abs(r["hours"] - 0.2) > 1e-9 or not r["hours"] * 3600 < k["wall_budget_h"] * 3600:
            raise LaunchError(f"BATCH {WIDE_BATCH} launch {lnum}: hours {r['hours']} must be 0.2 and under the probe's backstop wall_budget_h {k['wall_budget_h']}")
    for r in (x for x in records if x["batch"] == WIDE_BATCH and x["launch"] in WIDE_CHAIN_LAUNCHES and x.get("variant", "cold") == "cold"):
        if "ONLY AFTER THE CE READS LAUNCH 4" not in text(r):
            raise LaunchError(f"BATCH {WIDE_BATCH} launch {r['launch']} (the cold plan-(A) run) does not say it starts only after the CE reads launch 4 (the probe): {r['printed']}")
    # the soft child (the second chain): what it prints is DERIVED from its controls entry (the modulus), and it waits for the probe, is re-priced, and says it is a 10x softer W_281 with ONE variable
    soft, parent = chains[1], chains[0]
    e1 = kids[soft]["skeleton_law_coeffs"]["E1_pa"]
    cold_soft = cold[WIDE_CHAIN_LAUNCHES[1]]
    for needle in (f"E1 = E2 = {e1:g}", f"G0 {e1 / 2:g} Pa sim = {e1 / 2 * 25:g} Pa physical", "ONE variable against " + parent, "10x SOFTER", f"THIS CHILD STARTS ONLY AFTER THE W_RS_281 PROBE (LAUNCH 4) PASSES AND THE CE HAS READ IT",
                   f"RE-PRICED it from the probe's S28 s/step (sessions = ceil({kids[soft]['price_basis']['steps_upper']} x s/step / 34992)", "b86_soft_card.json --w-281 D --w-281-soft D"):
        if needle not in text(cold_soft):
            raise LaunchError(f"BATCH {WIDE_BATCH} launch {WIDE_CHAIN_LAUNCHES[1]} ({soft}) does not print {needle!r} (derived from the controls); it prints {cold_soft['printed']}")
    s2 = [r for r in records if r["batch"] == WIDE_BATCH and r["launch"] == WIDE_CHAIN_LAUNCHES[0] and r.get("variant") == "restart"]
    if len(s2) != 1 or not all(k in text(s2[0]) for k in ("R8", "A4", "THE CE MUST FIRST SCORE SESSION 1")):
        raise LaunchError(f"BATCH {WIDE_BATCH} launch {WIDE_CHAIN_LAUNCHES[0]} as a restarted session 2 does not print, before it runs, that the CE must first score session 1 (R8, A4): {[r['printed'] for r in s2]}")
    s2s = [r for r in records if r["batch"] == WIDE_BATCH and r["launch"] == WIDE_CHAIN_LAUNCHES[1] and r.get("variant") == "restart"]
    if len(s2s) != 1 or not all(k in text(s2s[0]) for k in ("A4s", "THE CE MUST FIRST SCORE THE PREVIOUS SESSION OF W_281_SOFT")):
        raise LaunchError(f"BATCH {WIDE_BATCH} launch {WIDE_CHAIN_LAUNCHES[1]} as a restarted session does not print, before it runs, that the CE must first score the previous session (A4s): {[r['printed'] for r in s2s]}")
    if "THE CE MUST FIRST SCORE SESSION 1" in text(s2s[0]):
        raise LaunchError(f"BATCH {WIDE_BATCH} launch {WIDE_CHAIN_LAUNCHES[1]} ({soft}) prints the W_281 order (R8 is W_281's: A4 is its stop rule; the soft child has A4s, A4s', A4s'')")


def check_s32_probes(records: list, controls: Path, batches: dict, launches: dict) -> None:
    """BATCH 90 (the S32 restart probes, docket 20261116-2150-case-s32-restart-probes). Its launches are the controls' restart-probe children of the series y_mca, one each, in the controls' order, each a PROBE launch (never a cold one);
    every number a launch prints is DERIVED from its controls entry (the source child, the write's index, the restart time, the stop step, the FAIL median), its hours are the child's own wall budget, and it says the long run waits for the CE."""
    b = S32_PROBE_BATCH
    if b not in launches:
        return
    kids = {c["child_id"]: c for c in json.loads(controls.read_text())["children"] if c.get("child_id")}
    s37 = set(batches[S37_BATCH][0].split()) if S37_BATCH in batches else set()      # BATCH 95's children are checked by check_s37_run1
    probes = [i for i, c in kids.items() if c.get("series") == "y_mca" and c.get("restart_source_child") is not None and c.get("restart_kind") not in ("fixed_dt", "adaptive_dt", "probe_arm") and i not in s37]      # BATCH 92's warm-up is checked by check_fd_probe
    mine = {r["launch"]: r for r in records if r["batch"] == b and r.get("variant") == "probe"}
    if sorted(mine) != [1, 2] or len(probes) != 2 or any(r["launch"] in (1, 2) for r in records if r["batch"] == b and r.get("variant", "cold") != "probe"):
        raise LaunchError(f"BATCH {b}: probe launches {sorted(mine)} and probe children {probes}; the decision is launches 1 and 2, one restart probe child each, and no cold or restarted variant of either")
    for lnum, want in zip((1, 2), probes):
        r, k = mine[lnum], kids[want]
        run = re.search(r"\b(\d{8}-\d{6})\b", k["_every_number_and_its_source"]["restart_source_child"])
        ms = re.search(r"full write at ([0-9.]+) s \(uniform/time index", k["role"])
        fail = re.search(r"diluteMaxSlip` over the 75 steps above ([0-9.]+) mm/s", k["_what_a_failing_run_looks_like"])
        if r["children"] != [want] or run is None or ms is None or fail is None:
            raise LaunchError(f"BATCH {b} launch {lnum} runs {r['children']}, the restart probe {want}; its controls entry must name the old run id, the restart time and the FAIL median ({run}, {ms}, {fail})")
        if k["stop_after_step"] != k["restart_source_index"] + k["restart_probe_steps"] or k["restart_probe_steps"] != 75 or kids[k["restart_source_child"]].get("stop_after_step") is not None:
            raise LaunchError(f"BATCH {b}: {want}'s stop_after_step {k['stop_after_step']} is not restart_source_index {k['restart_source_index']} + 75 (or its source is a dry run)")
        if abs(r["hours"] - k["wall_budget_h"]) > 1e-9:
            raise LaunchError(f"BATCH {b} launch {lnum}: hours {r['hours']} is not the probe's wall_budget_h {k['wall_budget_h']} (its own backstop)")
        t = "\n".join(l for l in r["printed"] if not l.startswith("Batch "))
        for needle in (f"the {want} RESTART PROBE", f"the case-after-run tarball of the old run {run.group(1)}", f"restarts {k['restart_source_child']} from its full write at {format((decimal.Decimal(ms.group(1)) * 1000).normalize(), 'f')} ms (uniform/time index {k['restart_source_index']}",
                       f"stop_after_step {k['stop_after_step']}", "LAUNCHED ONLY AFTER THE CE READS BOTH PROBES", "label carrier; FAIL above 37 of 75", "FAIL above 10 times the old run"):
            if needle not in t:
                raise LaunchError(f"BATCH {b} launch {lnum} does not print {needle!r} (derived from the controls); it prints {r['printed']}")


def check_s37_run1(records: list, controls: Path, batches: dict, launches: dict) -> None:
    """BATCH 95 (S37 run 1; design 2026-11-21-S37-continuous-skeleton-lumen-transition.md rev. 2 section 7, DECISIONS D8). THREE launches on the 1-core runtime: launch 1 = the fixed-step readers (restart_kind fixed_dt, a RESTART PROBE of the S34
    tarball, no reference library), launch 2 = the free-step arms (restart_kind adaptive_dt, a RESTART PROBE, the s36 reference library because it holds the shipped arms B_FREE / B_FREE_3373), launch 3 = the seeded start-up pair (a SEEDED
    cold start, the s36 library for START_B). Each launch's children are the batch's own, in the controls' order; its hours are the sum of their wall budgets; a child that names solver_library names s36 and no other; every number a launch
    prints (the write index, the stop step, the fixed steps, the state release) is derived from the controls."""
    b = S37_BATCH
    if b not in launches:
        return
    kids = {c["child_id"]: c for c in json.loads(controls.read_text())["children"] if c.get("child_id")}
    order = [i for i in kids if i in set(batches[b][0].split())]
    mine = {r["launch"]: r for r in records if r["batch"] == b}
    variants = sorted((r["launch"], r.get("variant", "cold")) for r in records if r["batch"] == b)
    if variants != [(1, "probe"), (2, "probe"), (3, "cold")]:
        raise LaunchError(f"BATCH {b}: launch variants {variants}; the decision is launches 1 and 2 restart probes and launch 3 a seeded cold start, no restarted variant of any")
    want = {1: [i for i in order if kids[i].get("restart_kind") == "fixed_dt"], 2: [i for i in order if kids[i].get("restart_kind") == "adaptive_dt"],
            3: [i for i in order if kids[i].get("restart_kind") is None and kids[i].get("mm_seed_child")]}
    if sorted(sum(want.values(), [])) != sorted(order) or len(order) != 10:
        raise LaunchError(f"BATCH {b}: the controls' children by role {want} do not partition the ten children of the batch {order}")
    for lnum, group in want.items():
        r = mine[lnum]
        if r["children"] != group:
            raise LaunchError(f"BATCH {b} launch {lnum} runs {r['children']}; the controls' children of this role, in the controls' order, are {group}")
        hours = sum(kids[i]["wall_budget_h"] for i in group)
        if abs(r["hours"] - hours) > 1e-9:
            raise LaunchError(f"BATCH {b} launch {lnum}: hours {r['hours']} is not the sum of the wall budgets {hours} of {group}")
        arms = {i: kids[i].get("solver_library") for i in group}
        if any(v not in (None, "s36") for v in arms.values()) or (lnum == 1 and any(arms.values())) or (lnum > 1 and r["library_passed"] != ["s36"]):
            raise LaunchError(f"BATCH {b} launch {lnum}: solver_library {arms}, library passed {r['library_passed']}; the shipped arms (the children whose id starts B_ or START_B) name s36 and nothing else, launch 1 names none, launches 2 and 3 pass s36")
        if {i for i, v in arms.items() if v} != {i for i in group if i.startswith(("B_", "START_B"))}:
            raise LaunchError(f"BATCH {b} launch {lnum}: the children that name solver_library {sorted(i for i, v in arms.items() if v)} are not exactly the shipped arms (B_FREE, B_FREE_3373, START_B)")
    run = re.search(r"\brun (\d{8}-\d{6})\b", kids[want[1][0]]["restart_price"]["source"])
    ms = re.search(r"t = ([0-9.]+) s\)", kids[want[1][0]]["role"])
    ms3 = re.search(r"t = ([0-9.]+) ms", kids["S37_FREE_3373"]["role"])
    if run is None or ms is None or ms3 is None:
        raise LaunchError(f"BATCH {b}: S37_8 must name the returned run id (restart_price.source) and the restart time (role, 't = ... s)'); S37_FREE_3373 its restart time (role, 't = ... ms')")
    at_ms = format((decimal.Decimal(ms.group(1)) * 1000).normalize(), "f")
    if any(kids[i]["stop_after_step"] != kids[i]["restart_source_index"] + kids[i]["restart_probe_steps"] for i in want[1] + want[2]) or any(kids[i]["stop_after_step"] != 60 for i in want[3]):
        raise LaunchError(f"BATCH {b}: stop_after_step must be restart_source_index + restart_probe_steps for every restarted child and 60 for the start-up pair")
    idx = {kids[i]["restart_source_index"] for i in want[1] + ["S37_FREE", "B_FREE"]}
    idx3 = {kids[i]["restart_source_index"] for i in ("S37_FREE_3373", "B_FREE_3373")}
    rel = {kids[i]["restart_state_release"] for i in want[1] + ["S37_FREE", "B_FREE"]}
    rel3 = {kids[i]["restart_state_release"] for i in ("S37_FREE_3373", "B_FREE_3373")}
    if len(idx) != 1 or len(idx3) != 1 or rel != {"s34"} or rel3 != {"s33"} or {kids[i]["restart_source_child"] for i in want[1] + want[2]} != {"FD_W"}:
        raise LaunchError(f"BATCH {b}: the restarted children must read FD_W's write {sorted(idx)} (s34) and the 3373 pair its write {sorted(idx3)} (s33): {sorted(rel)} / {sorted(rel3)}")
    needles = {1: (f"the case-after-run tarball of the S34 run {run.group(1)}", f"write at {at_ms} ms (uniform/time index {next(iter(idx))}", "at fixed dt " + " / ".join(f"{kids[i]['fixed_delta_t_s']:.0e}" for i in want[1]) + " s for " + str(kids[want[1][0]]["restart_probe_steps"]) + " steps each", "IN THIS ORDER at concurrency 1",
                    f"stop_after_step {kids[want[1][0]]['stop_after_step']}", "restart_state_release s34", "no reference library"),
               2: (f"the case-after-run tarball of the S34 run {run.group(1)}", f"index {next(iter(idx3))} (t = {ms3.group(1)} ms", f"stop_after_step {kids['S37_FREE']['stop_after_step']}", f"stop_after_step {kids['S37_FREE_3373']['stop_after_step']}",
                    "restart_state_release s33", "solver_library s36", "IN THIS ORDER at concurrency 1"),
               3: ("SEEDED COLD start", "START_B runs release ee3551ab (solver_library s36)", f"stop_after_step {kids['START_S37']['stop_after_step']}", "IN THIS ORDER at concurrency 1")}
    for lnum, ns in needles.items():
        t = "\n".join(l for l in mine[lnum]["printed"] if not l.startswith("Batch "))
        for needle in ns:
            if needle not in t:
                raise LaunchError(f"BATCH {b} launch {lnum} does not print {needle!r} (derived from the controls); it prints {mine[lnum]['printed']}")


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


def check_late_slide(records: list, controls: Path, batches: dict, launches: dict) -> None:
    """BATCH 96 (the late-slide probe; design 2026-11-24-probe-late-slide.md rev. 1 + 1a). FOUR launches on the 1-core runtime, every one a RESTART PROBE (a tarball restart of fork run D's write 1370, restart_kind probe_arm): launch 1 =
    the 50-step gate pair, launch 2 = the two full children that follow the gate (recorded here for the gate's exit 0), launch 3 = the tau arm, launch 4 = the s36-library arm. The groups are read from the controls (steps, tau_v_s, solver_library),
    never from the child ids; the hours are the sum of the wall budgets; the library is passed on launch 4 only; every number a launch prints (the run id, the write index and time, the stop step, the gate's words) is derived from the controls."""
    b = LATE_SLIDE_BATCH
    if b not in launches:
        return
    kids = {c["child_id"]: c for c in json.loads(controls.read_text())["children"] if c.get("child_id")}
    order = [i for i in kids if i in set(batches[b][0].split())]
    mine = {r["launch"]: r for r in records if r["batch"] == b}
    variants = sorted((r["launch"], r.get("variant", "cold")) for r in records if r["batch"] == b)
    if variants != [(1, "probe"), (2, "probe"), (3, "probe"), (4, "probe")] or len(order) != 6 or any(kids[i].get("restart_kind") != "probe_arm" for i in order):
        raise LaunchError(f"BATCH {b}: launch variants {variants} and children {order}; the decision is four restart probes and six probe_arm children")
    src_tau = {kids[kids[i]["restart_source_child"]]["tau_v_s"] for i in order}
    def group(c: dict) -> int:
        return 1 if c["restart_probe_steps"] == 50 else 4 if c.get("solver_library") else 3 if c["tau_v_s"] not in src_tau else 2
    want = {l_: [i for i in order if group(kids[i]) == l_] for l_ in (1, 2, 3, 4)}
    if sorted(sum(want.values(), [])) != sorted(order) or [len(want[l_]) for l_ in (1, 2, 3, 4)] != [2, 2, 1, 1]:
        raise LaunchError(f"BATCH {b}: the controls' children by role {want} do not make the launches 2 / 2 / 1 / 1 (gate pair, full pair, tau arm, library arm)")
    for lnum, grp in want.items():
        r = mine[lnum]
        hours = sum(kids[i]["wall_budget_h"] for i in grp)
        if r["children"] != grp or abs(r["hours"] - hours) > 1e-9:
            raise LaunchError(f"BATCH {b} launch {lnum} runs {r['children']} for {r['hours']} h; the controls' children of this role, in the controls' order, are {grp} for {hours} h (the sum of their wall budgets)")
        if r["library_passed"] != (["s36"] if lnum == 4 else []) or [kids[i].get("solver_library") for i in grp] != (["s36"] if lnum == 4 else [None] * len(grp)):
            raise LaunchError(f"BATCH {b} launch {lnum}: library passed {r['library_passed']}, solver_library {[kids[i].get('solver_library') for i in grp]}; launch 4 (CTRL36) passes s36 and names it, launches 1-3 name none and pass none")
    src = {kids[i]["restart_source_child"] for i in order}
    idx = {kids[i]["restart_source_index"] for i in order}
    if len(src) != 1 or idx != {1370} or {kids[i]["restart_state_release"] for i in order} != {"s34"} or any(kids[i]["stop_after_step"] != kids[i]["restart_source_index"] + kids[i]["restart_probe_steps"] for i in order):
        raise LaunchError(f"BATCH {b}: the six children must restart ONE source {sorted(src)} at write {sorted(idx)} (s34), each stopping at restart_source_index + restart_probe_steps")
    run = re.search(r"\brun (\d{8}-\d{6})\b", kids[order[0]]["_every_number_and_its_source"]["restart_source_child, restart_source_index"])
    src_child = kids[next(iter(src))]
    ms = format((decimal.Decimal(str(src_child["write_interval_s"])) * 1000).normalize(), "f")      # D's write at t = write_interval_s (0.0242 s) = 24.2 ms
    if run is None:
        raise LaunchError(f"BATCH {b}: the children's _every_number_and_its_source must name the returned run id ('run YYYYMMDD-HHMMSS' in restart_source_child, restart_source_index)")
    for lnum, grp in want.items():
        t = "\n".join(l for l in mine[lnum]["printed"] if not l.startswith("Batch "))
        needles = [f"the case-after-run tarball of run {run.group(1)}", f"write at {ms} ms (uniform/time index 1370", f"stop_after_step {kids[grp[0]]['stop_after_step']}", "restart_state_release s34", "IN THIS ORDER at concurrency 1"]
        needles += {1: ["the GATE step (scripts/slide_probe_gate.py, G1 and G2) runs after this launch"], 2: ["the gate exited 0: both children run", "the SAME Colab runtime as launch 1"], 3: ["no reference library"], 4: ["the s36 reference library is cloned (CTRL36)"]}[lnum]
        for needle in needles:
            if needle not in t:
                raise LaunchError(f"BATCH {b} launch {lnum} does not print {needle!r} (derived from the controls); it prints {mine[lnum]['printed']}")


def check_late_slide_gate(cell: str, controls: Path = CONTROLS) -> list:
    """BATCH 96 launch 2 reads the gate's exit file (slide_probe_gate.py; rev. 1a item 3): exit 0 gives both children, exit 10 CTRL37 alone (and half the hours), exit 2, any other text and a MISSING file are each refused, with their own words.
    Also: a launch of the batch without RESTART_FROM, with another run's tarball, or at CONCURRENCY 2 is refused. -> the lines printed."""
    names, fn = notebook_names(cell), launch_functions(cell)
    if LATE_SLIDE_BATCH not in names["LAUNCHES"]:
        return []
    one_core = {"batches": names["ONE_CORE_BATCHES"], "threads": names["ONE_CORE_MKL_THREADS"]}
    def plan(launch: int, gate, restart=FAKE_RESTART, concurrency: int = 1) -> dict:
        return fn["launch_plan"](LATE_SLIDE_BATCH, launch, names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"], names["REFERENCE_LIBRARY_BY_LAUNCH"], concurrency,
                                 say=lambda _l: None, one_core=one_core, restart_from=restart, gate_exit_file=gate)
    both, only = names["LAUNCHES"][LATE_SLIDE_BATCH][2]
    out = []
    p0, p10 = plan(2, gate_file("0\n")), plan(2, gate_file("10\n"))
    if p0["only"] != both or p0["hours"] != only or p10["only"] != both.split()[0] or abs(p10["hours"] - only / 2) > 1e-9:
        raise LaunchError(f"BATCH {LATE_SLIDE_BATCH} launch 2: gate exit 0 selects {p0['only']!r} ({p0['hours']} h), exit 10 selects {p10['only']!r} ({p10['hours']} h); want {both!r} ({only} h) and the first child alone ({only / 2} h)")
    out.append(f"gate exit 0 -> {p0['only']!r}; exit 10 -> {p10['only']!r}")
    for label, thunk, why in (("gate exit 2 (G1 FAIL)", lambda: plan(2, gate_file("2\n")), "the gate exited '2'"), ("gate exit file missing", lambda: plan(2, gate_file(None)), "needs the gate's exit file"),
                              ("gate exit file holds 1", lambda: plan(2, gate_file("1\n")), "the gate exited '1'"), ("gate exit file empty", lambda: plan(2, gate_file("")), "the gate exited ''"),
                              ("launch 2 without any gate file argument", lambda: plan(2, None), "needs the gate's exit file"),
                              ("launch 1 without RESTART_FROM", lambda: plan(1, None, restart=""), "needs RESTART_FROM"), ("launch 3 with another run's tarball", lambda: plan(3, None, restart="/content/drive/x/20261120-205355-am2020-main-case/a.tar.gz"), "does not name it"),
                              ("launch 3 at CONCURRENCY 2", lambda: plan(3, None, concurrency=2), "CONCURRENCY must be 1")):
        try:
            thunk()
        except ValueError as error:
            if why not in str(error):
                raise LaunchError(f"BATCH {LATE_SLIDE_BATCH}: {label} was refused, but not for {why!r}: {error}")
            out.append(f"{label} refused: {why}")
        else:
            raise LaunchError(f"BATCH {LATE_SLIDE_BATCH}: {label} was ACCEPTED by launch_plan")
    return out


def check_fd_probe(records: list, controls: Path, batches: dict, launches: dict) -> None:
    """BATCH 92 (the fixed-dt warm-up, FD_W alone) and BATCH 94 (its three readers; probe design rev. 3). Each is ONE launch, a PROBE launch (never cold), whose children are the controls' restart_kind fixed_dt children of that role IN THE
    CONTROLS' ORDER (a reader is a fixed_dt child with write_every_step; the warm-up has none): the warm-up restarts the S33 tarball, every reader is a TARBALL restart of the warm-up's returned write (restart_source_child = the warm-up,
    restart_source_index its write, restart_state_release s34). Every number the launch prints is derived from the controls, and its hours are the sum of the children's wall budgets."""
    kids = [c for c in json.loads(controls.read_text())["children"] if c.get("restart_kind") == "fixed_dt"]
    s37 = set(batches[S37_BATCH][0].split()) if S37_BATCH in batches else set()      # BATCH 95's readers are the S37 build's, checked by check_s37_run1
    kids = [c for c in kids if c.get("child_id") not in s37]
    warm = [c for c in kids if "write_every_step" not in c]
    readers = [c for c in kids if "write_every_step" in c]
    for b, group, what in ((FD_WARM_BATCH, warm, "the warm-up"), (FD_PROBE_BATCH, readers, "the readers")):
        if b not in launches:
            continue
        mine = [r for r in records if r["batch"] == b]
        probe = [r for r in mine if r.get("variant") == "probe"]
        if not group or [r["launch"] for r in probe] != [1] or [r for r in mine if r.get("variant", "cold") != "probe"]:
            raise LaunchError(f"BATCH {b}: {what} {[c['child_id'] for c in group]} (at least one needed) and probe launches {[r['launch'] for r in probe]}; the decision is ONE launch, a restart probe, and no cold or restarted variant of it")
        r = probe[0]
        if r["children"] != [c["child_id"] for c in group]:
            raise LaunchError(f"BATCH {b} launch 1 runs {r['children']}; the controls' children of this role, in the controls' order, are {[c['child_id'] for c in group]} "
                              f"({'the warm-up alone: the readers are BATCH ' + str(FD_PROBE_BATCH) if b == FD_WARM_BATCH else 'the three readers, no warm-up: FD_W is BATCH ' + str(FD_WARM_BATCH)})")
        hours = sum(c["wall_budget_h"] for c in group)
        if abs(r["hours"] - hours) > 1e-9:
            raise LaunchError(f"BATCH {b} launch 1: hours {r['hours']} is not the sum of the wall budgets {hours} of {[c['child_id'] for c in group]}")
        t = "\n".join(l for l in r["printed"] if not l.startswith("Batch "))
        first = group[0]
        run = re.search(r"\brun (\d{8}-\d{6})\b", first["restart_price"]["source"])
        ms = re.search(r"t = ([0-9.]+) s\)", first["role"])
        if run is None or ms is None or any(c["stop_after_step"] != c["restart_source_index"] + c["restart_probe_steps"] for c in group):
            raise LaunchError(f"BATCH {b}: the controls entry of {first['child_id']} must name the returned run id (restart_price.source), the restart time (role, 't = ... s)') and stop_after_step = restart_source_index + restart_probe_steps for each child ({run}, {ms})")
        at_ms = format((decimal.Decimal(ms.group(1)) * 1000).normalize(), "f")
        if b == FD_WARM_BATCH:
            w = first
            needles = (f"the {w['child_id']} warm-up", f"the case-after-run tarball of the S33 run {run.group(1)}", f"{w['child_id']} restarts {w['restart_source_child']} from its full write at {at_ms} ms (uniform/time index {w['restart_source_index']}",
                       f"stop_after_step {w['stop_after_step']}", "FD_8 / FD_7 / FD_6 are BATCH 94", "restart_kind fixed_dt is the one exception")
        else:
            srcs = {c["restart_source_child"] for c in group}
            idxs = {c["restart_source_index"] for c in group}
            if len(srcs) != 1 or len(idxs) != 1 or any(c.get("restart_state_release") != "s34" or "restart_from_child" in c or "restart_index" in c for c in group):
                raise LaunchError(f"BATCH {b}: the readers {[c['child_id'] for c in group]} must be tarball restarts of ONE write of ONE warm-up ({sorted(srcs)}, {sorted(idxs)}) declaring restart_state_release s34, with no sibling keys")
            src = next(iter(srcs))
            if src not in {c["child_id"] for c in warm} or next(iter(idxs)) <= next(c for c in warm if c["child_id"] == src)["restart_source_index"]:
                raise LaunchError(f"BATCH {b}: the readers' source {src} must be the warm-up and its write index above the warm-up's own restart_source_index")
            needles = (f"the case-after-run tarball of the S34 run {run.group(1)}", f"{src}'s last write", f"from its full write at {at_ms} ms (uniform/time index {next(iter(idxs))}",
                       " / ".join(f"{c['fixed_delta_t_s']:g}" for c in group) + " s", " / ".join(str(c["restart_probe_steps"]) for c in group) + " steps",
                       "stop_after_step " + " / ".join(str(c["stop_after_step"]) for c in group), "IN THIS ORDER at concurrency 1", "restart_state_release s34", "log.stepWatcher")
        for needle in needles:
            if needle not in t:
                raise LaunchError(f"BATCH {b} launch 1 does not print {needle!r} (derived from the controls); it prints {r['printed']}")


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
    child = "P73_G4_r3_40"
    out = {}
    for b in one_core["batches"]:
        batches = {b: (child, 7.5, "S25 synthetic 1-core entry")}
        lines: list = []
        try:
            probe1 = 1 in PROBE_LAUNCHES.get(b, ())      # S32 (BATCH 90): launch 1 is a restart probe, refused without its RESTART_FROM
            chain = {b: {1: (child, 7.5), 2: (child, 7.5)}} if b in RESTART_OPTIONAL or probe1 else {}      # a chain batch (BATCH 81) is refused without its LAUNCHES entry
            seed1 = 1 in SEED_LAUNCHES.get(b, ())      # BATCH 91: launch 1 is a SEEDED chain start (the OLD gate tarball), refused without its SEED_FROM
            plan = fn["launch_plan"](b, 1, batches, chain, {}, {}, concurrency, say=lines.append, one_core=one_core, restart_from=FAKE_RESTART if probe1 else "", seed_from=FAKE_SEED if seed1 else "")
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


def negatives(cell: str, controls: Path = CONTROLS, selected: int = 72) -> list:
    """Each defect, applied to a copy of the notebook cell or to a launch's argv, must be REFUSED for
    its stated reason. Returns (label, the refusal's first line) per case; raises AssertionError if one
    is accepted or refused for another reason."""
    base = check_launches(cell, controls, selected)
    newest = _live_literal(cell, "BATCH")[1]   # the default BATCH: the newest entry that is not staged
    argv1 = next(r["argv"] for r in base if r["batch"] == 72 and r["launch"] == 1)
    argv2 = next(r["argv"] for r in base if r["batch"] == 72 and r["launch"] == 2)
    if "--s22-solver" not in argv1 or "--s22-solver" in argv2:
        raise AssertionError("the notebook as it stands must pass --s22-solver on launch 1 only")
    i = argv1.index("--s22-solver")
    argv73 = next(r["argv"] for r in base if r["batch"] == 73 and r["launch"] == 1)
    if "--s22-solver" in argv73 or "--p2prime-solver" in argv73:
        raise AssertionError("BATCH 73 must pass no reference-library flag")
    argv74 = next(r["argv"] for r in base if r["batch"] == 74 and r["launch"] == 1)
    if "--s22-solver" in argv74 or "--p2prime-solver" in argv74:
        raise AssertionError("BATCH 74 must pass no reference-library flag")
    argv75 = next(r["argv"] for r in base if r["batch"] == 75 and r["launch"] == 1)
    if "--s22-solver" in argv75 or "--p2prime-solver" in argv75:
        raise AssertionError("BATCH 75 must pass no reference-library flag")
    cases = [
        ("BATCH 73 argv WITH --s22-solver", lambda: runner_accepts(argv73 + ["--s22-solver", FAKE_SOLVER], controls),
         "built for nothing"),
        ("BATCH 73 split into two launches", lambda: check_launches(
            mutate(cell, r"^LAUNCHES = \{", 'LAUNCHES = {\n    73: {1: ("P73_G4_r3_40", 5.0), 2: ("P73_G40_40", 10.1)},'), controls, selected),
         "ONE session and must have no LAUNCHES entry"),
        ("BATCH 73 loses a child", lambda: check_launches(
            _replace_all(cell, '73: ("P73_G4_r3_40 P73_G40_40", 10.1,', '73: ("P73_G4_r3_40", 10.1,', 1), controls, selected),
         "is ONE session of"),
        ("BATCH 73 names a child the controls do not define", lambda: check_launches(
            cell, _controls_without(controls, "P73_G40_40"), selected), "not child_ids in mainCaseControls.json"),
        ("BATCH 73 given a reference library by launch", lambda: check_launches(
            mutate(cell, r"^    \(72, 2\): False,", "    (72, 2): False,\n    (73, 1): True,"), controls, selected),
         "which REFERENCE_LIBRARY_BY_BATCH does not"),
        ("BATCH 73 at LAUNCH 2", lambda: fn_launch73(cell, 2, controls), "no launch split"),
        ("BATCH 73 at CONCURRENCY 1", lambda: fn_launch73(cell, 1, controls, concurrency=1), "CONCURRENCY 2"),
        # BATCH 74 (D74, the passive-field diagnostic): ONE session, ONE child, CONCURRENCY 2, no library
        ("BATCH 74 argv WITH --s22-solver", lambda: runner_accepts(argv74 + ["--s22-solver", FAKE_SOLVER], controls),
         "built for nothing"),
        ("BATCH 74 argv WITH --p2prime-solver", lambda: runner_accepts(argv74 + ["--p2prime-solver", FAKE_SOLVER], controls),
         "built for nothing"),
        ("BATCH 74 split into two launches", lambda: check_launches(
            mutate(cell, r"^LAUNCHES = \{", 'LAUNCHES = {\n    74: {1: ("D74_refI", 4.6), 2: ("D74_refI", 1.0)},'), controls, selected),
         "ONE session and must have no LAUNCHES entry"),
        ("BATCH 74 gains a second child", lambda: check_launches(
            _replace_all(cell, '74: ("D74_refI", 4.6,', '74: ("D74_refI P73_G4_r3_40", 4.6,', 1), controls, selected),
         "is ONE session of"),
        ("BATCH 74 loses its child", lambda: check_launches(
            _replace_all(cell, '74: ("D74_refI", 4.6,', '74: ("", 4.6,', 1), controls, selected),
         "is ONE session of"),
        ("BATCH 74 names a child the controls do not define", lambda: check_launches(
            cell, _controls_without(controls, "D74_refI"), selected), "not child_ids in mainCaseControls.json"),
        ("BATCH 74 given a reference library by launch", lambda: check_launches(
            mutate(cell, r"^    \(72, 2\): False,", "    (72, 2): False,\n    (74, 1): True,"), controls, selected),
         "which REFERENCE_LIBRARY_BY_BATCH does not"),
        ("BATCH 74 at LAUNCH 2", lambda: fn_launch73(cell, 2, controls, batch=74), "no launch split"),
        ("BATCH 74 at CONCURRENCY 1", lambda: fn_launch73(cell, 1, controls, concurrency=1, batch=74), "CONCURRENCY 2"),
        ("BATCH 74 at CONCURRENCY 3", lambda: fn_launch73(cell, 1, controls, concurrency=3, batch=74), "CONCURRENCY 2"),
        # BATCH 75 (D75, the re-run of the D74 measurement on rev. 3.1): ONE session, ONE child, CONCURRENCY 2, no library
        ("BATCH 75 argv WITH --s22-solver", lambda: runner_accepts(argv75 + ["--s22-solver", FAKE_SOLVER], controls),
         "built for nothing"),
        ("BATCH 75 argv WITH --p2prime-solver", lambda: runner_accepts(argv75 + ["--p2prime-solver", FAKE_SOLVER], controls),
         "built for nothing"),
        ("BATCH 75 split into two launches", lambda: check_launches(
            mutate(cell, r"^LAUNCHES = \{", 'LAUNCHES = {\n    75: {1: ("D75_refI", 4.5), 2: ("D75_refI", 1.0)},'), controls, selected),
         "ONE session and must have no LAUNCHES entry"),
        ("BATCH 75 gains a second child", lambda: check_launches(
            _replace_all(cell, '75: ("D75_refI", 4.5,', '75: ("D75_refI D74_refI", 4.5,', 1), controls, selected),
         "is ONE session of"),
        ("BATCH 75 loses its child", lambda: check_launches(
            _replace_all(cell, '75: ("D75_refI", 4.5,', '75: ("", 4.5,', 1), controls, selected),
         "is ONE session of"),
        ("BATCH 75 names a child the controls do not define", lambda: check_launches(
            cell, _controls_without(controls, "D75_refI"), selected), "not child_ids in mainCaseControls.json"),
        ("BATCH 75 given a reference library by launch", lambda: check_launches(
            mutate(cell, r"^    \(72, 2\): False,", "    (72, 2): False,\n    (75, 1): True,"), controls, selected),
         "which REFERENCE_LIBRARY_BY_BATCH does not"),
        ("BATCH 75 at LAUNCH 2", lambda: fn_launch73(cell, 2, controls, batch=75), "no launch split"),
        ("BATCH 75 at CONCURRENCY 1", lambda: fn_launch73(cell, 1, controls, concurrency=1, batch=75), "CONCURRENCY 2"),
        ("BATCH 75 at CONCURRENCY 3", lambda: fn_launch73(cell, 1, controls, concurrency=3, batch=75), "CONCURRENCY 2"),
        # S25, the 1-core runtime batches (76, 77): CONCURRENCY 1, ONE solver thread, NO pinned MKL_CBWR (design section 12.1); the BATCH 72-75 branches are not reused
        ("a 1-core batch at CONCURRENCY 2", lambda: check_one_core(cell, controls, concurrency=2), "CONCURRENCY must be 1"),
        ("a 1-core batch at CONCURRENCY 3", lambda: check_one_core(cell, controls, concurrency=3), "CONCURRENCY must be 1"),
        ("a 1-core batch that loses its thread pin", lambda: check_one_core(
            _replace_all(cell, "runner_args = ['--mkl-threads', str(one_core['threads'])]", "runner_args = []", 1), controls),
         "must carry --mkl-threads"),
        ("a 1-core batch that pins an MKL CNR branch again", lambda: check_one_core(
            _replace_all(cell, "runner_args = ['--mkl-threads', str(one_core['threads'])]",
                         "runner_args = ['--mkl-threads', str(one_core['threads']), '--mkl-cbwr', 'AVX2,STRICT']", 1), controls),
         "NO --mkl-cbwr"),
        ("BATCH 76 launch 3 swaps a pair (B before A)", lambda: check_launches(
            _replace_all(cell, '3: ("RT_P73_A RT_P73_B RT_5a_A RT_5a_B S25_5a_tan S25_5a_tan_half", 4.1)}',
                         '3: ("RT_P73_B RT_P73_A RT_5a_A RT_5a_B S25_5a_tan S25_5a_tan_half", 4.1)}', 1), controls, selected),
         "in this order"),
        ("BATCH 76 launch 3 runs the 5a pair before the RT pairs", lambda: check_launches(
            _replace_all(cell, '3: ("RT_P73_A RT_P73_B RT_5a_A RT_5a_B S25_5a_tan S25_5a_tan_half", 4.1)}',
                         '3: ("S25_5a_tan S25_5a_tan_half RT_P73_A RT_P73_B RT_5a_A RT_5a_B", 4.1)}', 1), controls, selected),
         "in this order"),
        ("BATCH 76 launch 2 clones the baseline library", lambda: check_launches(
            mutate(cell, r"^    \(76, 2\): False,", "    (76, 2): True,"), controls, selected), "built for nothing"),
        ("BATCH 76 launch 1 does not clone the baseline library", lambda: check_launches(
            mutate(cell, r"^    \(76, 1\): True,", "    (76, 1): False,"), controls, selected), "--baseline-solver was not passed"),
        ("BATCH 76 loses its CONCURRENCY 1 forcing", lambda: check_launches(
            _concurrency(cell, 76, None), controls, selected),
         "CONCURRENCY must be 1"),
        ("the baseline tag is not its digest's prefix", lambda: check_launches(
            mutate(cell, r"^BASELINE_TAG = 'digest-[0-9a-f]{12}'$", "BASELINE_TAG = 'digest-000000000000'"), controls, selected),
         "is not 'digest-' + the first 12 hex"),
        ("BATCH 76 clones another release as its baseline", lambda: check_launches(
            _replace_all(cell, "76: ('baseline', BASELINE_TAG, BASELINE_REPO_DIGEST,", "76: ('baseline', S22REF_TAG, S22REF_REPO_DIGEST,", 1), controls, selected),
         "must be the baseline library"),
        ("a 1-core batch with 6 solver threads", lambda: check_one_core(
            mutate(cell, r"^ONE_CORE_MKL_THREADS = 1$", "ONE_CORE_MKL_THREADS = 6"), controls),
         "ONE_CORE_MKL_THREADS must be 1"),
        # S25.1 BATCH 78: ONE session, both arms of every pair in it, sequential in the generator's matrix order, the baseline library cloned once
        ("BATCH 78 runs OFF_B before OFF_A (a pair runs A then B)", lambda: check_launches(
            _replace_all(cell, '78: ("B78_OFF_A B78_OFF_B B78_CTL_1', '78: ("B78_OFF_B B78_OFF_A B78_CTL_1', 1), controls, selected),
         "in this order"),
        ("BATCH 78 runs the 5a pair before the control pair", lambda: check_launches(
            _replace_all(cell, 'B78_CTL_1 B78_CTL_2 B78_RT_5a_A B78_RT_5a_B", 7.8,', 'B78_RT_5a_A B78_RT_5a_B B78_CTL_1 B78_CTL_2", 7.8,', 1), controls, selected),
         "in this order"),
        ("BATCH 78 loses a child", lambda: check_launches(
            _replace_all(cell, 'B78_RT_5a_A B78_RT_5a_B", 7.8,', 'B78_RT_5a_A", 7.8,', 1), controls, selected),
         "in this order"),
        ("BATCH 78 split into two launches", lambda: check_launches(
            mutate(cell, r"^LAUNCHES = \{", 'LAUNCHES = {\n    78: {1: ("B78_OFF_A B78_OFF_B", 7.5), 2: ("B78_CTL_1 B78_CTL_2 B78_RT_5a_A B78_RT_5a_B", 0.3)},'), controls, selected),
         "ONE session (both arms of every pair share it) and must have no LAUNCHES entry"),
        ("BATCH 78 at LAUNCH 2", lambda: fn_launch73(cell, 2, controls, concurrency=1, batch=78), "no launch split"),
        ("BATCH 78 does not clone the baseline library", lambda: check_launches(
            mutate(cell, r"^    \(78, 1\): True,", "    (78, 1): False,"), controls, selected), "--baseline-solver was not passed"),
        ("BATCH 78 clones another release as its baseline", lambda: check_launches(
            _replace_all(cell, "78: ('baseline', BASELINE_TAG, BASELINE_REPO_DIGEST,", "78: ('baseline', S22REF_TAG, S22REF_REPO_DIGEST,", 1), controls, selected),
         "must be the baseline library"),
        ("BATCH 78 loses its CONCURRENCY 1 forcing", lambda: check_launches(
            _concurrency(cell, 78, None), controls, selected),
         "CONCURRENCY must be 1"),
        ("BATCH 78 names a child the controls do not define", lambda: check_launches(
            cell, _controls_without(controls, "B78_CTL_2"), selected), "not child_ids in mainCaseControls.json"),
        # BATCH 79, the Y-bifurcation gate: ONE session, ONE child, the 1-core runtime, no LAUNCHES entry, no reference library
        ("BATCH 79 names a child the controls do not define", lambda: check_launches(
            cell, _controls_without(controls, "B79_Y_GATE"), selected), "not child_ids in mainCaseControls.json"),
        ("BATCH 79 runs a second child", lambda: check_launches(
            _replace_all(cell, '79: ("B79_Y_GATE", 9.4,', '79: ("B79_Y_GATE B78_CTL_1", 9.4,', 1), controls, selected), "in this order"),
        ("BATCH 79 split into two launches", lambda: check_launches(
            mutate(cell, r"^LAUNCHES = \{", 'LAUNCHES = {\n    79: {1: ("B79_Y_GATE", 9.4), 2: ("B79_Y_GATE", 0.1)},'), controls, selected),
         "must have no LAUNCHES entry"),
        ("BATCH 79 at LAUNCH 2", lambda: fn_launch73(cell, 2, controls, concurrency=1, batch=79), "no launch split"),
        ("BATCH 79 forced to CONCURRENCY 2", lambda: check_launches(
            _concurrency(cell, 79, 2), controls, selected),
         "CONCURRENCY must be 1"),
        ("BATCH 79 given a reference library by launch", lambda: check_launches(
            mutate(cell, r"^    \(78, 1\): True,", "    (78, 1): True,\n    (79, 1): True,"), controls, selected),
         "which REFERENCE_LIBRARY_BY_BATCH does not"),
        ("BATCH 79 loses its CONCURRENCY 1 forcing", lambda: check_launches(
            _concurrency(cell, 79, None), controls, selected),
         "CONCURRENCY must be 1"),
        ("BATCH 79 dropped from the 1-core batches (it would run with six MKL threads)", lambda: check_launches(
            _one_core(cell, drop=79), controls, selected),
         "lacks it"),
        # BATCH 80, the symmetric Y: two launches on the 1-core runtime; launch 2 is RT_B's restart (RESTART_LAUNCHES), the one child in two launches
        ("BATCH 80 names a child the controls do not define", lambda: check_launches(
            cell, _controls_without(controls, "Y80_RT_A"), selected), "not child_ids in mainCaseControls.json"),
        ("BATCH 80 launch 2 without RESTART_FROM (it would run RT_B cold)", lambda: fn_launch80(cell, 2, controls, restart_from=""), "needs RESTART_FROM"),
        ("BATCH 80 launch 1 with a RESTART_FROM (a cold start restarted)", lambda: fn_launch80(cell, 1, controls, restart_from=FAKE_RESTART), "cold start must have RESTART_FROM empty"),
        ("BATCH 80 at LAUNCH 3", lambda: fn_launch80(cell, 3, controls, restart_from=""), "has launches"),
        ("BATCH 80 launch 2 names a child that no earlier launch ran", lambda: check_launches(
            _replace_all(cell, '"Y80_YS794_FLOW Y80_YS850_FLOW Y80_RT_A Y80_RT_B"', '"Y80_YS794_FLOW Y80_YS850_FLOW Y80_RT_A"', 2), controls, selected),
         "restart launch"),
        ("BATCH 80 launch 2 runs a second child", lambda: check_launches(
            _replace_all(cell, '2: ("Y80_RT_B", 0.2)', '2: ("Y80_RT_B Y80_RT_A", 0.2)', 1), controls, selected), "in this order"),
        ("BATCH 80 launch 1 swaps the pair (B before A)", lambda: check_launches(
            _replace_all(cell, '1: ("Y80_YS794_FLOW Y80_YS850_FLOW Y80_RT_A Y80_RT_B", 1.1)', '1: ("Y80_YS794_FLOW Y80_YS850_FLOW Y80_RT_B Y80_RT_A", 1.1)', 1), controls, selected),
         "in this order"),
        ("BATCH 80 launch 1 loses a child (the launches no longer partition the batch)", lambda: check_launches(
            _replace_all(cell, '1: ("Y80_YS794_FLOW Y80_YS850_FLOW Y80_RT_A Y80_RT_B", 1.1)', '1: ("Y80_YS794_FLOW Y80_RT_A Y80_RT_B", 1.1)', 1), controls, selected),
         "do not partition"),
        ("BATCH 80 given a reference library by launch", lambda: check_launches(
            mutate(cell, r"^    \(78, 1\): True,", "    (78, 1): True,\n    (80, 1): True,"), controls, selected),
         "which REFERENCE_LIBRARY_BY_BATCH does not"),
        ("the notebook loses RESTART_LAUNCHES (launch 2 would be checked as a cold start)", lambda: check_launches(
            _replace_all(cell, "RESTART_LAUNCHES = {80: (2,), 82: (2,), 83: (2,)}", "RESTART_LAUNCHES = {}", 1), controls, selected), "RESTART_LAUNCHES"),
        ("the shipped notebook carries a restart", lambda: check_launches(
            mutate(cell, r"^RESTART_FROM = ''$", "RESTART_FROM = '/content/drive/x.tar.gz'"), controls, selected), "must be a cold start"),
        ("BATCH 80 loses its CONCURRENCY 1 forcing", lambda: check_launches(
            _concurrency(cell, 80, None), controls, selected),
         "CONCURRENCY must be 1"),
        ("BATCH 80 dropped from the 1-core batches (it would run with six MKL threads)", lambda: check_launches(
            _one_core(cell, drop=80), controls, selected),
         "lacks it"),
        # BATCH 81, the plug chains: STAGED (in BATCHES, never the default), two launches = two chains, each cold or restarted, on the 1-core runtime, no library
        (f"BATCH = 81 (a STAGED batch as the default, {newest} being the newest entry)", lambda: check_default_batch(_set_literal(cell, "BATCH", "81")), "is STAGED"),
        (f"BATCH = 80 (the old default) while {newest} is the newest entry that is not staged", lambda: check_default_batch(_set_literal(cell, "BATCH", "80")), f"newest entry that is not staged is {newest}"),
        (f"BATCH = 79 while {newest} is the newest entry that is not staged", lambda: check_default_batch(_set_literal(cell, "BATCH", "79")), f"newest entry that is not staged is {newest}"),
        ("the staging released (STAGED empty) while BATCH = 81 (the old staged batch selected silently)", lambda: check_default_batch(_set_literal(cell, "BATCH", "81"), staged=()), f"newest entry that is not staged is {newest}"),
        (f"BATCH = {newest} with {newest} declared staged (the default would be a staged batch)", lambda: check_default_batch(cell, staged=(81, newest)), "is STAGED"),
        ("the notebook empties STAGED_BATCHES (81 could be selected silently)", lambda: check_launches(
            mutate(cell, r"^STAGED_BATCHES = \(81,\)$", "STAGED_BATCHES = ()"), controls, selected), "STAGED_BATCHES"),
        ("BATCH 81 names a child the controls do not define", lambda: check_launches(
            cell, _controls_without(controls, "Y81_YS850_PLUG"), selected), "not child_ids in mainCaseControls.json"),
        ("BATCH 81 launch 1 and 2 swapped (the YS850 chain first)", lambda: check_launches(
            _replace_all(cell, '81: {1: ("Y81_YS794_PLUG", 10.0), 2: ("Y81_YS850_PLUG", 10.0)}', '81: {1: ("Y81_YS850_PLUG", 10.0), 2: ("Y81_YS794_PLUG", 10.0)}', 1), controls, selected),
         "in this order"),
        ("BATCH 81 as ONE launch holding both chains", lambda: check_launches(
            _replace_all(cell, '81: {1: ("Y81_YS794_PLUG", 10.0), 2: ("Y81_YS850_PLUG", 10.0)}', '81: {1: ("Y81_YS794_PLUG Y81_YS850_PLUG", 10.0)}', 1), controls, selected),
         "its decision is the sessions"),
        ("BATCH 81 loses its LAUNCHES entry", lambda: check_launches(
            mutate(cell, r"^    81: \{1: \(\"Y81_YS794_PLUG\", 10.0\), 2: \(\"Y81_YS850_PLUG\", 10.0\)\},\n", ""), controls, selected), "the notebook refuses it"),
        ("BATCH 81 loses a child from its BATCHES entry", lambda: check_launches(
            _replace_all(cell, '81: ("Y81_YS794_PLUG Y81_YS850_PLUG", 10.0,', '81: ("Y81_YS794_PLUG", 10.0,', 1), controls, selected), "do not partition"),
        ("BATCH 81 at LAUNCH 3", lambda: fn_launch_chain(cell, 81, 3, controls), "has launches"),
        ("BATCH 81 forced to CONCURRENCY 2", lambda: check_launches(
            _concurrency(cell, 81, 2), controls, selected),
         "CONCURRENCY must be 1"),
        ("BATCH 81 loses its CONCURRENCY 1 forcing", lambda: check_launches(
            _concurrency(cell, 81, None), controls, selected),
         "CONCURRENCY must be 1"),
        ("BATCH 81 dropped from the 1-core batches (it would run with six MKL threads)", lambda: check_launches(
            _one_core(cell, drop=81), controls, selected), "lacks it"),
        ("BATCH 81 given a reference library by launch", lambda: check_launches(
            mutate(cell, r"^    \(78, 1\): True,", "    (78, 1): True,\n    (81, 1): True,"), controls, selected), "which REFERENCE_LIBRARY_BY_BATCH does not"),
        ("the notebook's RESTART_OPTIONAL drops launch 2 (the YS850 chain could not be restarted)", lambda: check_launches(
            _replace_all(cell, "RESTART_OPTIONAL = {81: (1, 2), 86: (3, 6), 87: (2,), 88: (2, 3), 89: (2,), 91: (1, 2, 3, 4)}", "RESTART_OPTIONAL = {81: (1,), 86: (3, 6), 87: (2,), 88: (2, 3), 89: (2,), 91: (1, 2, 3, 4)}", 1), controls, selected), "RESTART_OPTIONAL"),
        ("a restarted BATCH 81 launch that does not say it is a restart", lambda: check_launches(
            _replace_all(cell, "a RESTARTED session from {restart_from}", "a session from {restart_from}", 1), controls, selected), "RESTARTED session from the tarball"),
        ("a cold BATCH 81 launch that does not say it is a cold start", lambda: check_launches(
            _replace_all(cell, "'session 1, a COLD start'", "'session 1'", 1), controls, selected), "COLD start"),
        # BATCH 82, the confirming restart test (case-engineer 33): the DEFAULT; two launches of ONE child (leg 1 cold, leg 2 a restart from launch 1's tarball), on the 1-core runtime, no library
        ("BATCH 82 names a child the controls do not define", lambda: check_launches(
            cell, _controls_without(controls, "Y80_RT86_B"), selected), "not child_ids in mainCaseControls.json"),
        ("BATCH 82 launch 2 without RESTART_FROM (it would run leg 2 as a cold start)", lambda: fn_launch80(cell, 2, controls, restart_from="", batch=82), "needs RESTART_FROM"),
        ("BATCH 82 launch 1 with a RESTART_FROM (a cold start restarted)", lambda: fn_launch80(cell, 1, controls, restart_from=FAKE_RESTART, batch=82), "cold start must have RESTART_FROM empty"),
        ("BATCH 82 at LAUNCH 3", lambda: fn_launch80(cell, 3, controls, restart_from="", batch=82), "has launches"),
        ("BATCH 82 at CONCURRENCY 2", lambda: fn_launch80(cell, 1, controls, restart_from="", batch=82, concurrency=2), "CONCURRENCY must be 1"),
        ("BATCH 82 launch 2 names a child that no earlier launch ran", lambda: check_launches(
            _replace_all(cell, '82: {1: ("Y80_RT86_B", 0.2), 2: ("Y80_RT86_B", 0.2)}', '82: {1: ("Y80_RT86_B", 0.2), 2: ("Y80_RT_B", 0.2)}', 1), controls, selected), "restart launch"),
        ("BATCH 82 as ONE launch (leg 2 would never run)", lambda: check_launches(
            _replace_all(cell, '82: {1: ("Y80_RT86_B", 0.2), 2: ("Y80_RT86_B", 0.2)}', '82: {1: ("Y80_RT86_B", 0.2)}', 1), controls, selected), "is a restart launch"),
        ("BATCH 82 loses its LAUNCHES entry", lambda: check_launches(
            mutate(cell, r"^    82: \{1: \(\"Y80_RT86_B\", 0.2\), 2: \(\"Y80_RT86_B\", 0.2\)\},\n", ""), controls, selected), "its decision is the sessions"),
        ("BATCH 82 names a second child in its BATCHES entry (the launches no longer partition the batch)", lambda: check_launches(
            _replace_all(cell, '82: ("Y80_RT86_B", 0.2, "BATCH 82', '82: ("Y80_RT86_B Y80_RT_B", 0.2, "BATCH 82', 1), controls, selected), "do not partition"),
        ("the notebook's RESTART_LAUNCHES loses BATCH 82 launch 2 (it would be checked as a cold start)", lambda: check_launches(
            _replace_all(cell, "RESTART_LAUNCHES = {80: (2,), 82: (2,), 83: (2,)}", "RESTART_LAUNCHES = {80: (2,), 83: (2,)}", 1), controls, selected), "RESTART_LAUNCHES"),
        ("BATCH 82 loses its CONCURRENCY 1 forcing", lambda: check_launches(
            _concurrency(cell, 82, None), controls, selected),
         "CONCURRENCY must be 1"),
        ("BATCH 82 dropped from the 1-core batches (it would run with six MKL threads)", lambda: check_launches(
            _one_core(cell, drop=82), controls, selected), "lacks it"),
        ("BATCH 82 given a reference library by launch", lambda: check_launches(
            mutate(cell, r"^    \(78, 1\): True,", "    (78, 1): True,\n    (82, 1): True,"), controls, selected), "which REFERENCE_LIBRARY_BY_BATCH does not"),
        ("the notebook stops being a 1-core batch's STAGED literal: STAGED_BATCHES gains 83 (the default staged)", lambda: check_launches(
            mutate(cell, r"^STAGED_BATCHES = \(81,\)$", "STAGED_BATCHES = (81, 83)"), controls, selected), "STAGED_BATCHES"),
        # BATCH 83, the corrected restart retest (case-engineer 36): the DEFAULT; launch 1 holds the continuous arm Y80_RT_A AND Y80_RT86_B's leg 1 (ONE session, one CPU by construction), launch 2 is leg 2 (a restart from launch 1's tarball)
        ("BATCH 83 launch 2 without RESTART_FROM (it would run leg 2 as a cold start)", lambda: fn_launch80(cell, 2, controls, restart_from="", batch=83), "needs RESTART_FROM"),
        ("BATCH 83 launch 1 with a RESTART_FROM (a cold start restarted)", lambda: fn_launch80(cell, 1, controls, restart_from=FAKE_RESTART, batch=83), "cold start must have RESTART_FROM empty"),
        ("BATCH 83 at LAUNCH 3", lambda: fn_launch80(cell, 3, controls, restart_from="", batch=83), "has launches"),
        ("BATCH 83 at CONCURRENCY 2", lambda: fn_launch80(cell, 1, controls, restart_from="", batch=83, concurrency=2), "CONCURRENCY must be 1"),
        ("BATCH 83: the continuous arm in a THIRD session of its own, not with leg 1 (the BATCH 82 defect: arms on different CPUs)", lambda: check_launches(
            _replace_all(cell, '83: {1: ("Y80_RT86_B Y80_RT_A", 0.2), 2: ("Y80_RT86_B", 0.2)}', '83: {1: ("Y80_RT86_B", 0.2), 2: ("Y80_RT86_B", 0.2), 3: ("Y80_RT_A", 0.2)}', 1), controls, selected), "must share ONE cold launch"),
        ("BATCH 83 without the continuous arm in launch 1 (leg 1 alone; A left to another session)", lambda: check_launches(
            _replace_all(_replace_all(cell, '83: {1: ("Y80_RT86_B Y80_RT_A", 0.2), 2: ("Y80_RT86_B", 0.2)}', '83: {1: ("Y80_RT86_B", 0.2), 2: ("Y80_RT86_B", 0.2)}', 1), '83: ("Y80_RT86_B Y80_RT_A", 0.2, "BATCH 83', '83: ("Y80_RT86_B", 0.2, "BATCH 83', 1), controls, selected), "must share ONE cold launch"),
        ("BATCH 83 launch 1 names the arms in the wrong order (the runner follows the matrix order)", lambda: check_launches(
            _replace_all(cell, '83: {1: ("Y80_RT86_B Y80_RT_A", 0.2), 2: ("Y80_RT86_B", 0.2)}', '83: {1: ("Y80_RT_A Y80_RT86_B", 0.2), 2: ("Y80_RT86_B", 0.2)}', 1), controls, selected), "in this order"),
        ("BATCH 83 launch 2 restarts the continuous arm too", lambda: check_launches(
            _replace_all(cell, '83: {1: ("Y80_RT86_B Y80_RT_A", 0.2), 2: ("Y80_RT86_B", 0.2)}', '83: {1: ("Y80_RT86_B Y80_RT_A", 0.2), 2: ("Y80_RT86_B Y80_RT_A", 0.2)}', 1), controls, selected), "in this order"),
        ("BATCH 83 launch 2 names a child that no earlier launch ran", lambda: check_launches(
            _replace_all(cell, '83: {1: ("Y80_RT86_B Y80_RT_A", 0.2), 2: ("Y80_RT86_B", 0.2)}', '83: {1: ("Y80_RT86_B Y80_RT_A", 0.2), 2: ("Y80_RT_B", 0.2)}', 1), controls, selected), "restart launch"),
        ("BATCH 83 as ONE launch (leg 2 would never run)", lambda: check_launches(
            _replace_all(cell, '83: {1: ("Y80_RT86_B Y80_RT_A", 0.2), 2: ("Y80_RT86_B", 0.2)}', '83: {1: ("Y80_RT86_B Y80_RT_A", 0.2)}', 1), controls, selected), "is a restart launch"),
        ("BATCH 83 loses its LAUNCHES entry", lambda: check_launches(
            mutate(cell, r"^    83: \{1: \(\"Y80_RT86_B Y80_RT_A\", 0.2\), 2: \(\"Y80_RT86_B\", 0.2\)\},\n", ""), controls, selected), "its decision is the sessions"),
        ("BATCH 83 names a third child in its BATCHES entry (the launches no longer partition the batch)", lambda: check_launches(
            _replace_all(cell, '83: ("Y80_RT86_B Y80_RT_A", 0.2, "BATCH 83', '83: ("Y80_RT86_B Y80_RT_A Y80_RT_B", 0.2, "BATCH 83', 1), controls, selected), "do not partition"),
        ("the notebook's RESTART_LAUNCHES loses BATCH 83 launch 2 (it would be checked as a cold start)", lambda: check_launches(
            _replace_all(cell, "RESTART_LAUNCHES = {80: (2,), 82: (2,), 83: (2,)}", "RESTART_LAUNCHES = {80: (2,), 82: (2,)}", 1), controls, selected), "RESTART_LAUNCHES"),
        ("BATCH 83 loses its CONCURRENCY 1 forcing", lambda: check_launches(
            _concurrency(cell, 83, None), controls, selected),
         "CONCURRENCY must be 1"),
        ("BATCH 83 dropped from the 1-core batches (it would run with six MKL threads)", lambda: check_launches(
            _one_core(cell, drop=83), controls, selected), "lacks it"),
        ("BATCH 83 given a reference library by launch", lambda: check_launches(
            mutate(cell, r"^    \(78, 1\): True,", "    (78, 1): True,\n    (83, 1): True,"), controls, selected), "which REFERENCE_LIBRARY_BY_BATCH does not"),
        (f"BATCH = 82 (the VOID retest as the default while {newest} is the newest entry that is not staged)", lambda: check_default_batch(_set_literal(cell, "BATCH", "82")), f"newest entry that is not staged is {newest}"),
        ("the notebook stops appending --restart-from after launch_plan", lambda: check_launches(
            _replace_all(cell, RESTART_ASSEMBLY, "[]", 1), controls, selected), "no longer appends the restart flag"),
        # every 1-core batch, built or not, is held to CONCURRENCY 1 by check_one_core (read from ONE_CORE_BATCHES)
        ("BATCH 77 loses its CONCURRENCY 1 forcing (a 1-core batch no launch check builds)", lambda: check_one_core(_concurrency(cell, 77, None), controls),
         "must force every 1-core batch"),
        ("BATCH 84 loses its CONCURRENCY 1 forcing (the 1-core check)", lambda: check_one_core(_concurrency(cell, 84, None), controls),
         "must force every 1-core batch"),
        # S26 BATCH 84, the smoke: TWO cold launches on the 1-core runtime, sequential in matrix order, no reference library
        ("BATCH 84 loses its CONCURRENCY 1 forcing", lambda: check_launches(_concurrency(cell, 84, None), controls, selected), "CONCURRENCY must be 1"),
        ("BATCH 84 forced to CONCURRENCY 2", lambda: check_launches(_concurrency(cell, 84, 2), controls, selected), "CONCURRENCY must be 1"),
        ("BATCH 84 dropped from the 1-core batches (it would run with six MKL threads)", lambda: check_launches(_one_core(cell, drop=84), controls, selected), "lacks it"),
        ("BATCH 84 launch 1 runs RT_5a_B before RT_5a_A (a pair runs A then B)", lambda: check_launches(
            _replace_all(cell, '84: {1: ("S26_5a_B S26_RT_5a_A S26_RT_5a_B ', '84: {1: ("S26_5a_B S26_RT_5a_B S26_RT_5a_A ', 1), controls, selected), "in this order"),
        ("BATCH 84 launch 2 also runs S26_5a_B (the launches no longer partition the batch)", lambda: check_launches(
            _replace_all(cell, '2: ("S26_5a_C", 6.9)}', '2: ("S26_5a_C S26_5a_B", 6.9)}', 1), controls, selected), "do not partition"),
        ("BATCH 84 loses launch 2 (S26_5a_C never runs)", lambda: check_launches(
            _replace_all(cell, ', 2: ("S26_5a_C", 6.9)}', '}', 1), controls, selected), "do not partition"),
        ("BATCH 84 given a reference library by launch", lambda: check_launches(
            mutate(cell, r"^    \(78, 1\): True,", "    (78, 1): True,\n    (84, 1): True,"), controls, selected), "which REFERENCE_LIBRARY_BY_BATCH does not"),
        # BATCH 86, the wide clot in the Y without friction: FOUR launches (1, 3, 4, 6) on the 1-core runtime, no library; launch 1 = the gates and the dry runs (cold only), launches 3 and 6 = the W_281 and W_281_SOFT chains (RESTART_OPTIONAL), launch 4 the probe
        ("BATCH 86 loses its CONCURRENCY 1 forcing (the 1-core check)", lambda: check_one_core(_concurrency(cell, 86, None), controls), "must force every 1-core batch"),
        ("BATCH 86 loses its CONCURRENCY 1 forcing", lambda: check_launches(_concurrency(cell, 86, None), controls, selected), "CONCURRENCY must be 1"),
        ("BATCH 86 forced to CONCURRENCY 2", lambda: check_launches(_concurrency(cell, 86, 2), controls, selected), "CONCURRENCY must be 1"),
        ("BATCH 86 dropped from the 1-core batches (it would run with six MKL threads)", lambda: check_launches(_one_core(cell, drop=86), controls, selected), "lacks it"),
        ("BATCH 86 launch 1 runs a dry run before its gate (the matrix order)", lambda: check_launches(
            _replace_all(cell, '1: ("W_GATE_35 W_GATE_281 W_DRY_35 W_DRY_281"', '1: ("W_DRY_35 W_GATE_35 W_GATE_281 W_DRY_281"', 1), controls, selected), "in the controls' order"),
        ("BATCH 86 launch 3 also names a gate child (the launches no longer partition the batch)", lambda: check_launches(
            _replace_all(cell, '3: ("W_281", 9.7)', '3: ("W_GATE_35 W_281", 9.7)', 1), controls, selected), "do not partition"),
        ("BATCH 86 launch 3 names a gate child that launch 1 gave up (the partition holds; the controls say it is a gate)", lambda: check_launches(
            _replace_all(_replace_all(cell, '1: ("W_GATE_35 W_GATE_281 W_DRY_35 W_DRY_281"', '1: ("W_GATE_281 W_DRY_35 W_DRY_281"', 1), '3: ("W_281", 9.7)', '3: ("W_GATE_35 W_281", 9.7)', 1), controls, selected),
         "the gates and the dry runs are launch 1"),
        ("BATCH 86 launch 6 names a dry-run child that launch 1 gave up (the partition holds; the controls say it is a dry run)", lambda: check_launches(
            _replace_all(_replace_all(cell, '1: ("W_GATE_35 W_GATE_281 W_DRY_35 W_DRY_281"', '1: ("W_GATE_35 W_GATE_281 W_DRY_35"', 1), '6: ("W_281_SOFT", 9.7)', '6: ("W_DRY_281 W_281_SOFT", 9.7)', 1), controls, selected),
         "the gates and the dry runs are launch 1"),
        ("BATCH 86 launch 1 names a production child (W_281_SOFT moved into it, launch 6 dropped; the partition holds)", lambda: check_launches(
            _replace_all(_replace_all(cell, '1: ("W_GATE_35 W_GATE_281 W_DRY_35 W_DRY_281"', '1: ("W_GATE_35 W_GATE_281 W_DRY_35 W_DRY_281 W_281_SOFT"', 1), ', 6: ("W_281_SOFT", 9.7)}', '}', 1),
            controls, selected), "holds only the gates"),
        ("BATCH 86 launches 3 and 6 swapped (the soft child first)", lambda: check_launches(
            _replace_all(_replace_all(_replace_all(cell, '3: ("W_281", 9.7)', '3: ("W_X", 9.7)', 1), '6: ("W_281_SOFT", 9.7)', '6: ("W_281", 9.7)', 1), '3: ("W_X", 9.7)', '3: ("W_281_SOFT", 9.7)', 1), controls, selected), "it is the chain of W_281"),
        ("BATCH 86 launch 3 priced above its child's wall budget", lambda: check_launches(
            _replace_all(cell, '3: ("W_281", 9.7)', '3: ("W_281", 12.0)', 1), controls, selected), "wall_budget_h"),
        ("BATCH 86 launch 6 priced above its child's wall budget", lambda: check_launches(
            _replace_all(cell, '6: ("W_281_SOFT", 9.7)', '6: ("W_281_SOFT", 12.0)', 1), controls, selected), "wall_budget_h"),
        ("BATCH 86 loses launch 3 (W_281 never runs)", lambda: check_launches(
            _replace_all(cell, '3: ("W_281", 9.7), ', '', 1), controls, selected), "are not 1.."),
        ("BATCH 86 loses launch 6 (the soft child never runs)", lambda: check_launches(
            _replace_all(cell, ', 6: ("W_281_SOFT", 9.7)}', '}', 1), controls, selected), "do not partition"),
        ("BATCH 86 launch 2 is back (W_35's retired number reused for the soft child; the partition holds)", lambda: check_launches(
            _replace_all(cell, '6: ("W_281_SOFT", 9.7)}', '2: ("W_281_SOFT", 9.7)}', 1), controls, selected), "RETIRED_LAUNCHES"),
        ("BATCH 86 launch 5 is back (W_RS_35's retired number reused; the partition holds)", lambda: check_launches(
            _replace_all(cell, '6: ("W_281_SOFT", 9.7)}', '5: ("W_281_SOFT", 9.7)}', 1), controls, selected), "RETIRED_LAUNCHES"),
        ("BATCH 86 launches 1, 3, 4, 6 with the gaps NOT declared (RETIRED_LAUNCHES emptied)", lambda: _with_retired_launches({}, lambda: check_launches(cell, controls, selected)), "are not 1.."),
        ("BATCH 86 names a child the controls do not define", lambda: check_launches(
            cell, _controls_without(controls, "W_281"), selected), "not child_ids in mainCaseControls.json"),
        ("BATCH 86 loses its LAUNCHES entry", lambda: check_launches(
            mutate(cell, r"^    86: \{1: \(\"W_GATE_35 W_GATE_281 W_DRY_35 W_DRY_281\", 2.6\), 3: \(\"W_281\", 9.7\), 4: \(\"W_RS_281\", 0.2\), 6: \(\"W_281_SOFT\", 9.7\)\},\n", ""), controls, selected), "the notebook refuses it"),
        ("BATCH 86 given a reference library by launch", lambda: check_launches(
            mutate(cell, r"^    \(78, 1\): True,", "    (78, 1): True,\n    (86, 1): True,"), controls, selected), "which REFERENCE_LIBRARY_BY_BATCH does not"),
        ("BATCH 86 argv WITH --s26-solver (no child of it names the s26 library)", lambda: runner_accepts(
            next(r["argv"] for r in base if r["batch"] == 86 and r["launch"] == 3) + ["--s26-solver", FAKE_SOLVER], controls), "built for nothing"),
        ("BATCH 86 launch 1 with RESTART_FROM (a cold start)", lambda: fn_launch80(cell, 1, controls, restart_from=FAKE_RESTART, batch=86), "is a cold start"),
        ("BATCH 86 at LAUNCH 2 (W_35's retired number)", lambda: fn_launch80(cell, 2, controls, batch=86), "has launches [1, 3, 4, 6]"),
        ("BATCH 86 at LAUNCH 5 (W_RS_35's retired number)", lambda: fn_launch80(cell, 5, controls, batch=86), "has launches [1, 3, 4, 6]"),
        ("BATCH 86 at LAUNCH 7", lambda: fn_launch80(cell, 7, controls, batch=86), "has launches [1, 3, 4, 6]"),
        ("BATCH 86 at CONCURRENCY 2", lambda: fn_launch80(cell, 1, controls, batch=86, concurrency=2), "CONCURRENCY must be 1"),
        ("the notebook's RESTART_OPTIONAL drops BATCH 86 launch 3 (the W_281 chain could not be restarted)", lambda: check_launches(
            _replace_all(cell, "RESTART_OPTIONAL = {81: (1, 2), 86: (3, 6), 87: (2,), 88: (2, 3), 89: (2,), 91: (1, 2, 3, 4)}", "RESTART_OPTIONAL = {81: (1, 2), 86: (6,), 87: (2,), 88: (2, 3), 89: (2,), 91: (1, 2, 3, 4)}", 1), controls, selected), "RESTART_OPTIONAL"),
        ("the notebook's RESTART_OPTIONAL drops BATCH 86 launch 6 (the soft chain could not be restarted)", lambda: check_launches(
            _replace_all(cell, "RESTART_OPTIONAL = {81: (1, 2), 86: (3, 6), 87: (2,), 88: (2, 3), 89: (2,), 91: (1, 2, 3, 4)}", "RESTART_OPTIONAL = {81: (1, 2), 86: (3,), 87: (2,), 88: (2, 3), 89: (2,), 91: (1, 2, 3, 4)}", 1), controls, selected), "RESTART_OPTIONAL"),
        ("a restarted BATCH 86 chain session that does not say it is a restart", lambda: check_launches(
            _replace_all(cell, "a RESTARTED chain session from {restart_from}", "a chain session from {restart_from}", 1), controls, selected), "RESTARTED session from the tarball"),
        ("a cold BATCH 86 chain session that does not say it is a cold start", lambda: check_launches(
            _replace_all(cell, "'chain session 1, a COLD start'", "'chain session 1'", 1), controls, selected), "COLD start"),
        ("BATCH 86 chain launches not marked 'only after the CE reads launch 1'", lambda: check_launches(
            _replace_all(cell, "ONLY AFTER THE CE READS LAUNCH 1): ", "): ", 1), controls, selected), "only after the CE reads launch 1"),
        ("BATCH 86 launch 1 does not say that launches 3 and 6 wait for the CE", lambda: check_launches(
            _replace_all(cell, "START ONLY AFTER THE CE READS THIS ONE", "START WHEN THEY ARE READY", 1), controls, selected), "start only after the CE reads it"),
        ("BATCH 86 launch 3 session 2 prints no order to score session 1 first (R8, A4)", lambda: check_launches(
            _replace_all(cell, "            if launch == 3 and restart_from:\n", "            if False:\n", 1), controls, selected), "must first score session 1"),
        ("BATCH 86 launch 6 session 2 prints W_281's R8 order (it is not the soft child's rule)", lambda: check_launches(
            _replace_all(cell, "            if launch == 3 and restart_from:\n", "            if restart_from:\n", 1), controls, selected), "R8 is W_281's"),
        ("BATCH 86 launch 6 session 2 prints no order to score the previous session first (A4s)", lambda: check_launches(
            _replace_all(cell, "            if launch == 6 and restart_from:\n", "            if False:\n", 1), controls, selected), "must first score the previous session"),
        ("BATCH 86 launch 6 (the soft chain) does not say it waits for the probe", lambda: check_launches(
            _replace_all(cell, "THIS CHILD STARTS ONLY AFTER THE W_RS_281 PROBE (LAUNCH 4) PASSES AND THE CE HAS READ IT", "THIS CHILD STARTS WHEN READY", 1), controls, selected), "THIS CHILD STARTS ONLY AFTER THE W_RS_281 PROBE"),
        ("BATCH 86 launch 6 prints a modulus that is not the controls' (the notebook says 83.2)", lambda: check_launches(
            _replace_all(cell, "E1 = E2 = 8.32: G0 4.16 Pa sim = 104 Pa physical; ONE variable against W_281)", "E1 = E2 = 83.2: G0 41.6 Pa sim = 1040 Pa physical; ONE variable against W_281)", 1), controls, selected), "E1 = E2 = 8.32"),
        ("BATCH 86's controls give the soft child another modulus (the notebook still prints 8.32)", lambda: check_launches(
            cell, _controls_edit_child(controls, "W_281_SOFT", skeleton_law_coeffs={"E1_pa": 16.64, "E2_pa": 16.64, "D1": 0.107, "D2": 0.574, "kappa": 0.98}), selected), "E1 = E2 = 16.64"),
        ("BATCH 86 launch 6 does not say it is re-priced from the probe", lambda: check_launches(
            _replace_all(cell, "and only after the CE has RE-PRICED it from the probe", "and only after the CE has looked at the probe", 1), controls, selected), "RE-PRICED it from the probe"),
        ("BATCH 86 launch 6 prints the scoring command without --w-281 D (no matched-time table, 06's hand-off)", lambda: check_launches(
            _replace_all(cell, "b86_soft_card.json --w-281 D --w-281-soft D (the primary", "b86_soft_card.json --w-281-soft D (the primary", 1), controls, selected), "b86_soft_card.json --w-281 D --w-281-soft D"),
        # S28 R5: the restart probe (BATCH 86 launch 4)
        ("BATCH 86 launch 4 (a restart probe) run COLD", lambda: fn_launch80(cell, 4, controls, batch=86), "needs RESTART_FROM"),
        ("launch_plan stops refusing a cold restart probe", lambda: check_launches(
            _replace_all(cell, "            if not restart_from:\n                raise ValueError(f'BATCH 86 launch {launch} is a RESTART PROBE", "            if False:\n                raise ValueError(f'BATCH 86 launch {launch} is a RESTART PROBE", 1), controls, selected), "ACCEPTED it with RESTART_FROM empty"),
        ("the notebook's PROBE_LAUNCHES is emptied (the probes would be run cold or refused their tarball)", lambda: check_launches(
            _replace_all(cell, "PROBE_LAUNCHES = {86: (4,), 90: (1, 2), 92: (1,), 94: (1,), 95: (1, 2), 96: (1, 2, 3, 4)}", "PROBE_LAUNCHES = {}", 1), controls, selected), "PROBE_LAUNCHES"),
        ("the probe of W_281 prints a stop step that is not restart_source_index + 50", lambda: check_launches(
            _replace_all(cell, "2771, 2821)", "2771, 2831)", 1), controls, selected), "stop_after_step 2821"),
        ("the probe of W_281 prints a restart index that is not the controls'", lambda: check_launches(
            _replace_all(cell, "2771, 2821)", "2770, 2821)", 1), controls, selected), "uniform/time index 2771"),
        ("the probe of W_281 names another S27 run's tarball", lambda: check_launches(
            _replace_all(cell, "('W_RS_281', 'W_281', '20261020-190936'", "('W_RS_281', 'W_281', '20261020-190942'", 1), controls, selected), "the S27 cold run 20261020-190936"),
        ("the probe of W_281 prints the wrong restart time", lambda: check_launches(
            _replace_all(cell, "'48.28', 2771", "'48.2', 2771", 1), controls, selected), "at 48.28 ms"),
        ("launch 4 (a probe) priced above its backstop", lambda: check_launches(
            _replace_all(cell, '4: ("W_RS_281", 0.2)', '4: ("W_RS_281", 2.0)', 1), controls, selected), "must be 0.2"),
        ("a probe launch that does not say a failing probe stops S28", lambda: check_launches(
            _replace_all(cell, "A FAILING PROBE STOPS S28: ", "", 1), controls, selected), "A FAILING PROBE STOPS S28"),
        ("a probe launch that does not say the cold runs wait for the probe", lambda: check_launches(
            _replace_all(cell, "PASSES AND THE CE HAS READ IT')", "PASSES')", 1), controls, selected), "PASSES AND THE CE HAS READ IT"),
        ("a probe launch that drops the scoring key", lambda: check_launches(
            _replace_all(cell, "(the log key tornMaxDeltaA; a log without it is refused by the scorer)", "(the log)", 1), controls, selected), "tornMaxDeltaA"),
        ("the cold chain launches do not wait for the probes", lambda: check_launches(
            _replace_all(cell, "S28 R5: ONLY AFTER THE CE READS LAUNCH 4 (the W_RS_281 restart probe) AND IT PASSES - a FAILING probe STOPS S28", "", 1), controls, selected), "only after the CE reads launch 4"),
        ("a probe whose stop_after_step is not restart_source_index + 50 in the controls", lambda: check_launches(
            cell, _controls_edit_child(controls, "W_RS_281", stop_after_step=2822), selected), "is not restart_source_index"),
        # S32: the restart probes (BATCH 90), two launches
        ("BATCH 90 launch 1 (a restart probe) run COLD", lambda: fn_launch80(cell, 1, controls, batch=90), "needs RESTART_FROM"),
        ("BATCH 90 launch 2 (a restart probe) run COLD", lambda: fn_launch80(cell, 2, controls, batch=90), "needs RESTART_FROM"),
        ("launch_plan stops refusing a cold BATCH 90 probe", lambda: check_launches(
            _replace_all(cell, "        if not restart_from:\n            raise ValueError(f'BATCH 90 launch {launch} is a RESTART PROBE", "        if False:\n            raise ValueError(f'BATCH 90 launch {launch} is a RESTART PROBE", 1), controls, selected), "ACCEPTED it with RESTART_FROM empty"),
        ("BATCH 90 probe A prints a stop step that is not restart_source_index + 75", lambda: check_launches(
            _replace_all(cell, "1380, 1455)", "1380, 1465)", 1), controls, selected), "stop_after_step 1455"),
        ("BATCH 90 probe A prints a restart index that is not the controls'", lambda: check_launches(
            _replace_all(cell, "1380, 1455)", "1381, 1455)", 1), controls, selected), "uniform/time index 1380"),
        ("BATCH 90 probe B prints the wrong restart time", lambda: check_launches(
            _replace_all(cell, "'41.96454448', 2222", "'41.9645', 2222", 1), controls, selected), "at 41.96454448 ms"),
        ("BATCH 90 probes name another run's tarball", lambda: check_launches(
            _replace_all(cell, "'MCA_S29', '20261112-220330', '24.2'", "'MCA_S29', '20261113-112341', '24.2'", 1), controls, selected), "the old run 20261112-220330"),
        ("BATCH 90 launch 1 priced above the probe's backstop", lambda: check_launches(
            _replace_all(cell, '1: ("MCA_RS_A", 1.0)', '1: ("MCA_RS_A", 2.0)', 1), controls, selected), "its own backstop"),
        ("BATCH 90 launch 2 does not say the long run waits for the CE", lambda: check_launches(
            _replace_all(cell, "THE LONG RUN (MCA_S29 from t = 0 on the S32 build) IS LAUNCHED ONLY AFTER THE CE READS BOTH PROBES", "THE LONG RUN FOLLOWS", 1), controls, selected), "LAUNCHED ONLY AFTER THE CE READS BOTH PROBES"),
        ("BATCH 90 probe A's controls stop step is not restart_source_index + 75", lambda: check_launches(
            cell, _controls_edit_child(controls, "MCA_RS_A", stop_after_step=1456), selected), "is not restart_source_index"),
        ("BATCH 90 probe B's controls backstop is not the launch's hours", lambda: check_launches(
            cell, _controls_edit_child(controls, "MCA_RS_B", wall_budget_h=0.9), selected), "its own backstop"),
        # BATCH 92 (the fixed-dt warm-up, FD_W alone; verification 14 B1/B5/B6, probe design rev. 3): ONE launch, a restart probe, concurrency 1
        ("BATCH 92 launch 1 (a restart probe) run COLD", lambda: fn_launch80(cell, 1, controls, batch=92), "needs RESTART_FROM"),
        ("launch_plan stops refusing a cold BATCH 92 probe", lambda: check_launches(
            _replace_all(cell, "        if not restart_from:\n            raise ValueError(f'BATCH 92 launch {launch} is a RESTART PROBE", "        if False:\n            raise ValueError(f'BATCH 92 launch {launch} is a RESTART PROBE", 1), controls, selected), "ACCEPTED it with RESTART_FROM empty"),
        ("BATCH 92 at CONCURRENCY 2 (the 1-core branch)", lambda: fn_launch80(cell, 1, controls, restart_from=FAKE_RESTART, concurrency=2, batch=92), "CONCURRENCY must be 1"),
        ("BATCH 92 at CONCURRENCY 2 with 92 out of ONE_CORE_BATCHES (its own refusal)", lambda: fn_launch80(
            _one_core(cell, drop=92), 1, controls, restart_from=FAKE_RESTART, concurrency=2, batch=92), "alone on the 1-core runtime"),
        ("BATCH 92 with a SEED_FROM (the state is a restart, not a seed)", lambda: fn_launch80(cell, 1, controls, restart_from=FAKE_RESTART, batch=92, seed_from=FAKE_SEED), "would leave it silently inert"),
        ("BATCH 92 launch 2 (there is one)", lambda: fn_launch80(cell, 2, controls, restart_from=FAKE_RESTART, batch=92), "has launches [1]"),
        ("BATCH 92 out of PROBE_LAUNCHES and run with the tarball", lambda: fn_launch80(
            _replace_all(cell, "PROBE_LAUNCHES = {86: (4,), 90: (1, 2), 92: (1,), 94: (1,), 95: (1, 2), 96: (1, 2, 3, 4)}", "PROBE_LAUNCHES = {86: (4,), 90: (1, 2), 94: (1,), 95: (1, 2), 96: (1, 2, 3, 4)}", 1), 1, controls, restart_from=FAKE_RESTART, batch=92), "has launch 1 only"),
        ("BATCH 92 lists a reader beside the warm-up (rev. 2's four-child launch)", lambda: check_launches(
            _replace_all(cell, '92: {1: ("FD_W", 2.5)}', '92: {1: ("FD_W FD_8", 2.5)}', 1), controls, selected), "do not partition the batch"),
        ("BATCH 92 prints a stop step that is not restart_source_index + 500", lambda: check_launches(
            _replace_all(cell, "3373, 3873)", "3373, 3874)", 1), controls, selected), "stop_after_step 3873"),
        ("BATCH 92 prints the wrong restart time", lambda: check_launches(
            _replace_all(cell, "'10.3737908', 3373", "'10.37', 3373", 1), controls, selected), "at 10.3737908 ms"),
        ("BATCH 92 names another run's tarball", lambda: check_launches(
            _replace_all(cell, "'MCA_NT', '20261119-114818', '10.3737908'", "'MCA_NT', '20261112-220330', '10.3737908'", 1), controls, selected), "the S33 run 20261119-114818"),
        ("BATCH 92 priced at other than the backstop", lambda: check_launches(
            _replace_all(cell, '92: {1: ("FD_W", 2.5)}', '92: {1: ("FD_W", 2.0)}', 1), controls, selected), "sum of the wall budgets"),
        ("BATCH 92 not forced to concurrency 1 by LAUNCH_CONCURRENCY", lambda: check_launches(
            _concurrency(cell, 92, None), controls, selected), "CONCURRENCY must be 1"),
        ("BATCH 92 out of ONE_CORE_BATCHES (no --mkl-threads 1)", lambda: check_launches(
            _one_core(cell, drop=92), controls, selected), "ONE_CORE_BATCHES"),
        # BATCH 94 (the fixed-dt probe on FD_W's returned write; probe design rev. 3 R3.5 row 14): ONE launch, a restart probe, concurrency 1, three TARBALL restarts of one write
        ("BATCH 94 launch 1 (a restart probe) run COLD (RESTART_FROM empty)", lambda: fn_launch80(cell, 1, controls, batch=94), "needs RESTART_FROM"),
        ("launch_plan stops refusing a cold BATCH 94 probe", lambda: check_launches(
            _replace_all(cell, "        if not restart_from:\n            raise ValueError(f'BATCH 94 launch {launch} is a RESTART PROBE", "        if False:\n            raise ValueError(f'BATCH 94 launch {launch} is a RESTART PROBE", 1), controls, selected), "ACCEPTED it with RESTART_FROM empty"),
        ("BATCH 94 at CONCURRENCY 2 (the 1-core branch)", lambda: fn_launch80(cell, 1, controls, restart_from=FAKE_RESTART, concurrency=2, batch=94), "CONCURRENCY must be 1"),
        ("BATCH 94 at CONCURRENCY 2 with 94 out of ONE_CORE_BATCHES (its own refusal)", lambda: fn_launch80(
            _one_core(cell, drop=94), 1, controls, restart_from=FAKE_RESTART, concurrency=2, batch=94), "ONE session at CONCURRENCY 1"),
        ("BATCH 94 with a SEED_FROM (the state is a restart, not a seed)", lambda: fn_launch80(cell, 1, controls, restart_from=FAKE_RESTART, batch=94, seed_from=FAKE_SEED), "would leave it silently inert"),
        ("BATCH 94 launch 2 (there is one)", lambda: fn_launch80(cell, 2, controls, restart_from=FAKE_RESTART, batch=94), "has launches [1]"),
        ("BATCH 94 out of PROBE_LAUNCHES and run with the tarball", lambda: fn_launch80(
            _replace_all(cell, "PROBE_LAUNCHES = {86: (4,), 90: (1, 2), 92: (1,), 94: (1,), 95: (1, 2), 96: (1, 2, 3, 4)}", "PROBE_LAUNCHES = {86: (4,), 90: (1, 2), 92: (1,), 95: (1, 2), 96: (1, 2, 3, 4)}", 1), 1, controls, restart_from=FAKE_RESTART, batch=94), "has launch 1 only"),
        ("BATCH 94 lists FD_6 first (the controls' order is FD_8, FD_7, FD_6)", lambda: check_launches(
            _replace_all(cell, '94: {1: ("FD_8 FD_7 FD_6", 3.5)}', '94: {1: ("FD_6 FD_7 FD_8", 3.5)}', 1), controls, selected), "in the controls' order"),
        ("BATCH 94 also runs the warm-up (rev. 2's four-child launch)", lambda: check_launches(
            _replace_all(cell, '94: {1: ("FD_8 FD_7 FD_6", 3.5)}', '94: {1: ("FD_W FD_8 FD_7 FD_6", 3.5)}', 1), controls, selected), "do not partition the batch"),
        ("BATCH 94 prints a stop step that is not the controls'", lambda: check_launches(
            _replace_all(cell, "(94, 1): ('FD_8', 'FD_W', '20261120-205355', '10.4025408', 3948, 3998)", "(94, 1): ('FD_8', 'FD_W', '20261120-205355', '10.4025408', 3948, 3999)", 1), controls, selected), "stop_after_step 3998 / 3998 / 4148"),
        ("BATCH 94 prints the wrong restart time", lambda: check_launches(
            _replace_all(cell, "(94, 1): ('FD_8', 'FD_W', '20261120-205355', '10.4025408', 3948, 3998)", "(94, 1): ('FD_8', 'FD_W', '20261120-205355', '10.40', 3948, 3998)", 1), controls, selected), "at 10.4025408 ms"),
        ("BATCH 94 prints another write index than the controls'", lambda: check_launches(
            _replace_all(cell, "(94, 1): ('FD_8', 'FD_W', '20261120-205355', '10.4025408', 3948, 3998)", "(94, 1): ('FD_8', 'FD_W', '20261120-205355', '10.4025408', 3873, 3998)", 1), controls, selected), "uniform/time index 3948"),
        ("BATCH 94 names another run's tarball", lambda: check_launches(
            _replace_all(cell, "(94, 1): ('FD_8', 'FD_W', '20261120-205355', '10.4025408', 3948, 3998)", "(94, 1): ('FD_8', 'FD_W', '20261119-114818', '10.4025408', 3948, 3998)", 1), controls, selected), "the S34 run 20261120-205355"),
        ("BATCH 95 prints a stop step that is not the controls'", lambda: check_launches(
            _replace_all(cell, "(95, 1): ('S37_8', 'FD_W', '20261120-205355', '10.4025408', 3948, 3998)", "(95, 1): ('S37_8', 'FD_W', '20261120-205355', '10.4025408', 3948, 3999)", 1), controls, selected), "stop_after_step 3998"),
        ("BATCH 95 prints the wrong restart time", lambda: check_launches(
            _replace_all(cell, "(95, 1): ('S37_8', 'FD_W', '20261120-205355', '10.4025408', 3948, 3998)", "(95, 1): ('S37_8', 'FD_W', '20261120-205355', '10.40', 3948, 3998)", 1), controls, selected), "write at 10.4025408 ms"),
        ("BATCH 95 prints another write index than the controls'", lambda: check_launches(
            _replace_all(cell, "(95, 1): ('S37_8', 'FD_W', '20261120-205355', '10.4025408', 3948, 3998)", "(95, 1): ('S37_8', 'FD_W', '20261120-205355', '10.4025408', 3873, 3998)", 1), controls, selected), "uniform/time index 3948"),
        ("BATCH 95 names another run's tarball", lambda: check_launches(
            _replace_all(cell, "(95, 1): ('S37_8', 'FD_W', '20261120-205355', '10.4025408', 3948, 3998)", "(95, 1): ('S37_8', 'FD_W', '20261119-114818', '10.4025408', 3948, 3998)", 1), controls, selected), "the S34 run 20261120-205355"),
        ("BATCH 95 launch 2 priced at other than its four backstops", lambda: check_launches(
            _replace_all(cell, '2: ("S37_FREE B_FREE S37_FREE_3373 B_FREE_3373", 8.0)', '2: ("S37_FREE B_FREE S37_FREE_3373 B_FREE_3373", 7.0)', 1), controls, selected), "sum of the wall budgets"),
        ("BATCH 95 launch 2 in another order than the controls'", lambda: check_launches(
            _replace_all(cell, '2: ("S37_FREE B_FREE S37_FREE_3373 B_FREE_3373", 8.0)', '2: ("B_FREE S37_FREE B_FREE_3373 S37_FREE_3373", 8.0)', 1), controls, selected), "in the controls' order"),
        ("BATCH 95: the shipped arm B_FREE loses its solver_library (it would run the S37 build)", lambda: check_launches(
            cell, _controls_edit_child(controls, "B_FREE", solver_library=...), selected), "are not exactly the shipped arms"),
        ("BATCH 95: S37_FREE names the s36 library (the arm under test would run the shipped build)", lambda: check_launches(
            cell, _controls_edit_child(controls, "S37_FREE", solver_library="s36"), selected), "are not exactly the shipped arms"),
        ("BATCH 94 priced at other than the three backstops", lambda: check_launches(
            _replace_all(cell, '94: {1: ("FD_8 FD_7 FD_6", 3.5)}', '94: {1: ("FD_8 FD_7 FD_6", 3.0)}', 1), controls, selected), "sum of the wall budgets"),
        ("BATCH 94's reader restarts from another index than its siblings'", lambda: check_launches(
            cell, _controls_edit_child(controls, "FD_7", restart_source_index=3873, restart_probe_steps=50, stop_after_step=3923), selected), "ONE write of ONE warm-up"),
        ("BATCH 94's reader no longer declares restart_state_release s34", lambda: check_launches(
            cell, _controls_edit_child(controls, "FD_7", restart_state_release="s33"), selected), "declaring restart_state_release s34"),
        ("BATCH 94's reader names the sibling keys again (the deleted role)", lambda: check_launches(
            cell, _controls_edit_child(controls, "FD_7", restart_from_child="FD_W", restart_index=3873), selected), "no sibling keys"),
        ("BATCH 94 not forced to concurrency 1 by LAUNCH_CONCURRENCY", lambda: check_launches(
            _concurrency(cell, 94, None), controls, selected), "CONCURRENCY must be 1"),
        ("BATCH 94 out of ONE_CORE_BATCHES (no --mkl-threads 1)", lambda: check_launches(
            _one_core(cell, drop=94), controls, selected), "ONE_CORE_BATCHES"),
        # BATCH 93 (the round vessel's geometry gate, release 1): ONE cold launch of the steady child; the hours, the iteration cap and the child are derived from the controls
        ("BATCH 93 launch 1 run with a RESTART_FROM (a restart would skip the mesh gate)", lambda: fn_launch80(cell, 1, controls, restart_from=FAKE_RESTART, batch=93), "must be empty"),
        ("BATCH 93 with a SEED_FROM (nothing reads it)", lambda: fn_launch80(cell, 1, controls, batch=93, seed_from=FAKE_SEED), "SEED_FROM is read only by"),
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
            _replace_all(_replace_all(cell, '93: {1: ("AX_STEADY", 2.0)}', '93: {1: ("MCA_S29", 2.0)}', 1), '93: ("AX_STEADY", 2.0,', '93: ("MCA_S29", 2.0,', 1), controls, selected), "the series ax_ret has the one child AX_STEADY"),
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
        (f"BATCH = 92 (the fixed-dt warm-up as the default while {newest} is the newest entry that is not staged)", lambda: check_default_batch(_set_literal(cell, "BATCH", "92")), f"newest entry that is not staged is {newest}"),
        (f"BATCH = 93 (the round vessel gate as the default while {newest} is the newest entry that is not staged)", lambda: check_default_batch(_set_literal(cell, "BATCH", "93")), f"newest entry that is not staged is {newest}"),
        # BATCH 85 is RETIRED (its S261_* children left the live controls): the entry stays as the record, launch_plan refuses it, no live table names it
        (f"BATCH = 85 (the retired batch as the default while {newest} is the newest entry that is not staged)", lambda: check_default_batch(_set_literal(cell, "BATCH", "85")), f"newest entry that is not staged is {newest}"),
        ("the notebook empties RETIRED_BATCHES (BATCH 85 could be launched)", lambda: check_launches(
            mutate(cell, r"^RETIRED_BATCHES = \{85: .*$", "RETIRED_BATCHES = {}"), controls, selected), "RETIRED_BATCHES"),
        ("launch_plan no longer refuses a retired batch", lambda: check_launches(
            _replace_all(cell, "    if batch in RETIRED_BATCHES:\n", "    if False:\n", 1), controls, selected), "did not refuse it"),
        ("a retired BATCH 85 child is back in the controls (half-retired)", lambda: check_launches(
            cell, _controls_with_child(controls, "S261_S1"), selected), "live children in the controls"),
        ("BATCH 85 reinstated in LAUNCHES (a retired batch in a live table)", lambda: check_launches(
            mutate(cell, r"^LAUNCHES = \{", 'LAUNCHES = {\n    85: {1: ("S261_S1_DRY", 0.3)},'), controls, selected), "is still in"),
        ("BATCH 85 reinstated in the 1-core batches (a retired batch in a live table)", lambda: check_launches(
            _one_core(cell, add=85), controls, selected), "is still in"),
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
        ("a second EXPECTED_TAG pin (the release re-pin would find two, or reach the shipped arm's pin)", lambda: check_launches(
            mutate(cell, r"^S36REF_TAG = .*$", "S36REF_TAG = 'digest-432d150d213f'\nEXPECTED_TAG = 'digest-432d150d213f'"), controls, selected), "can reach it"),
        ("BATCH 95 holds the baseline (release-e2a57db1) instead of the s36 library", lambda: check_launches(
            mutate(cell, r"^    95: \('s36', S36REF_TAG, S36REF_REPO_DIGEST, '--s36-solver', 'openfoam-blood-s36'\),$",
                   "    95: ('s36', BASELINE_TAG, BASELINE_REPO_DIGEST, '--s36-solver', 'openfoam-blood-s36'),"), controls, selected),
         "must be the s36 library at S36REF_TAG"),
        # BATCH 96 (the late-slide probe; rev. 1a items 3 and 10): the gate's exit file, the restart tarball's run, the s36 library on launch 4 alone, the hours and the printed numbers
        ("BATCH 96 launch 2 stops reading the gate's exit file", lambda: check_late_slide_gate(
            _replace_all(cell, "_gate = gate_exit_code(gate_exit_file) if launch == 2 else None", "_gate = 0 if launch == 2 else None", 1), controls), "gate exit 0 selects"),
        ("BATCH 96 gate_exit_code accepts every text", lambda: check_late_slide_gate(
            _replace_all(cell, "    if text not in ('0', '10'):", "    if False:", 1), controls), "ACCEPTED by launch_plan"),
        ("BATCH 96 launch 2 with the gate at 10 still runs both children", lambda: check_late_slide_gate(
            _replace_all(cell, "        if _gate == 10:\n            hours = hours / len(only.split())", "        if False:\n            hours = hours / len(only.split())", 1), controls), "gate exit 0 selects"),
        ("BATCH 96 launch 4 clones no library (CTRL36 would run the S37 build)", lambda: check_launches(
            mutate(cell, r"^    \(96, 4\): True,", "    (96, 4): False,"), controls, selected), "would refuse this argv"),
        ("BATCH 96 launch 1 clones the s36 library for nothing", lambda: check_launches(
            mutate(cell, r"^    \(96, 1\): False,", "    (96, 1): True,"), controls, selected), "built for nothing"),
        ("BATCH 96 prints a stop step that is not the controls'", lambda: check_launches(
            _replace_all(cell, "(96, 1): ('CTRL37_G', 'MCA_TT_S36_R18', '20261120-205849', '24.2', 1370, 1420)", "(96, 1): ('CTRL37_G', 'MCA_TT_S36_R18', '20261120-205849', '24.2', 1370, 1421)", 1), controls, selected), "stop_after_step 1420"),
        ("BATCH 96 names another run's tarball", lambda: check_launches(
            _replace_all(cell, "(96, 3): ('B_TV2', 'MCA_TT_S36_R18', '20261120-205849'", "(96, 3): ('B_TV2', 'MCA_TT_S36_R18', '20261120-205355'", 1), controls, selected), "does not name it"),
        ("BATCH 96 launch 2 priced at other than its two backstops", lambda: check_launches(
            _replace_all(cell, '2: ("CTRL37 A_FT0", 7.0)', '2: ("CTRL37 A_FT0", 6.0)', 1), controls, selected), "(the sum of their wall budgets)"),
        ("BATCH 96 launch 2 in the other order (the control after the arm)", lambda: check_launches(
            _replace_all(cell, '2: ("CTRL37 A_FT0", 7.0)', '2: ("A_FT0 CTRL37", 7.0)', 1), controls, selected), "in the controls' order"),
        ("BATCH 96 runs at CONCURRENCY 2 (no LAUNCH_CONCURRENCY entry)", lambda: check_launches(
            _replace_all(cell, "94: 1, 95: 1, 96: 1}", "94: 1, 95: 1}", 1), controls, selected), "CONCURRENCY must be 1"),
        ("BATCH 84 argv WITH --s26-solver (no child of it names the s26 library)", lambda: runner_accepts(
            next(r["argv"] for r in base if r["batch"] == 84 and r["launch"] == 1) + ["--s26-solver", FAKE_SOLVER], controls), "built for nothing"),
        ("BATCH 75 declared a 1-core batch (its branch needs CONCURRENCY 2)", lambda: check_launches(
            _one_core(cell, add=75), controls, selected),
         "CONCURRENCY must be 1"),
        ("a multi-core batch whose argv carries the 1-core pin", lambda: check_launches(
            _replace_all(cell, "'library': library, 'runner_args': runner_args}",
                         "'library': library, 'runner_args': ['--mkl-threads', '1']}", 1), controls, selected),
         "a multi-core batch must pass (0, '')"),
        ("the shipped notebook restarts", lambda: check_launches(
            mutate(cell, r"^RESTART_FROM = ''$", "RESTART_FROM = '/content/drive/x.tar.gz'"), controls, selected),
         "must be a cold start"),
        ("launch 2 argv WITH --s22-solver", lambda: runner_accepts(argv2 + ["--s22-solver", FAKE_SOLVER], controls),
         "built for nothing"),
        ("launch 1 argv WITHOUT --s22-solver", lambda: runner_accepts(argv1[:i] + argv1[i + 2:], controls),
         "--s22-solver was not passed"),
        ("launch 1 argv with an unknown flag", lambda: runner_accepts(argv1 + ["--s23-solver", "/x"], controls),
         "argparse rejects"),
        ("the notebook's table says launch 2 clones", lambda: check_launches(
            mutate(cell, r"^    \(72, 2\): False,", "    (72, 2): True,"), controls, selected), "built for nothing"),
        ("the notebook's table says launch 1 clones nothing", lambda: check_launches(
            mutate(cell, r"^    \(72, 1\): True,", "    (72, 1): False,"), controls, selected), "--s22-solver was not passed"),
        ("the notebook's table has no entry for launch 2", lambda: check_launches(
            mutate(cell, r"^    \(72, 2\): False,\n", ""), controls, selected), "has no entry in REFERENCE_LIBRARY_BY_LAUNCH"),
        ("the identity pair split across the launches", lambda: check_launches(
            mutate(cell, r'72: \{1: \("S23v_G4_r3 S23v_G4_r3_S22", ([\d.]+)\), 2: \("S23v_G4_nor3 S23v_G40", ([\d.]+)\)\}',
                   r'72: {1: ("S23v_G4_r3 S23v_G4_nor3", \1), 2: ("S23v_G4_r3_S22 S23v_G40", \2)}'), controls, selected),
         "must share ONE launch"),
        ("a child in no launch", lambda: check_launches(
            mutate(cell, r'2: \("S23v_G4_nor3 S23v_G40", ([\d.]+)\)\}', r'2: ("S23v_G4_nor3", \1)}'), controls, selected),
         "do not partition the batch"),
        ("a child in both launches", lambda: check_launches(
            mutate(cell, r'2: \("S23v_G4_nor3 S23v_G40", ([\d.]+)\)\}', r'2: ("S23v_G4_nor3 S23v_G40 S23v_G4_r3", \1)}'), controls, selected),
         "do not partition the batch"),
        ("a launch names a child the controls do not define", lambda: check_launches(
            _replace_all(cell, 'S23v_G40", 12.0', 'S23v_G40x", 12.0', 2), controls, selected), "not child_ids"),
        ("the default launch is 2", lambda: check_launches(
            mutate(cell, r"^LAUNCH = 1$", "LAUNCH = 2"), controls, selected), "must be LAUNCH = 1"),
        ("CONCURRENCY 1 on BATCH 72", lambda: check_launches(
            mutate(cell, r"^CONCURRENCY = 2$", "CONCURRENCY = 1"), controls, selected), "CONCURRENCY 2"),
        ("a launch the entry does not have", lambda: check_launches(
            mutate(cell, r"^    \(72, 2\): False,", "    (72, 2): False,\n    (72, 3): False,")
            .replace('2: ("S23v_G4_nor3 S23v_G40", 12.0)}', '2: ("S23v_G4_nor3 S23v_G40", 12.0), 4: ("S23v_G40", 1.0)}'),
            controls, selected), "are not 1.."),
    ]
    seen = []
    for label, run, why in cases:
        try:
            run()
        except LaunchError as error:
            if why not in str(error):
                raise AssertionError(f"{label}: refused for the WRONG reason: {error}")
            seen.append((label, str(error)))       # the WHOLE message: a fixed cut drifts as the batch tuples grow (BATCH 94 pushed "lacks it" past 150 characters)
            continue
        raise AssertionError(f"{label}: ACCEPTED; it must be refused")
    return seen


def _with_retired_launches(value: dict, run):
    """Run `run` with the selector's RETIRED_LAUNCHES temporarily replaced (a negative: the declared gaps removed)."""
    global RETIRED_LAUNCHES
    saved = RETIRED_LAUNCHES
    RETIRED_LAUNCHES = value
    try:
        return run()
    finally:
        RETIRED_LAUNCHES = saved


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


def fn_launch80(cell: str, launch: int, controls: Path, restart_from: str = "", concurrency: int = 1, batch: int = 80, seed_from: str = "") -> None:
    """The notebook's own launch_plan for BATCH 80 (or, with batch=82 / 83, the confirming restart test and its corrected retest) at a launch / RESTART_FROM the decision forbids."""
    names = notebook_names(cell)
    fn = launch_functions(cell)
    one_core = {"batches": names["ONE_CORE_BATCHES"], "threads": names["ONE_CORE_MKL_THREADS"]}
    try:
        fn["launch_plan"](batch, launch, names["BATCHES"], names["LAUNCHES"], names["REFERENCE_LIBRARY_BY_BATCH"],
                          names["REFERENCE_LIBRARY_BY_LAUNCH"], concurrency, say=lambda _line: None, one_core=one_core, restart_from=restart_from, seed_from=seed_from)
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
        for line in check_late_slide_gate(launch_cell(), CONTROLS):
            print(f"  BATCH {LATE_SLIDE_BATCH} gate: {line}")
    except LaunchError as error:
        fail(str(error))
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
