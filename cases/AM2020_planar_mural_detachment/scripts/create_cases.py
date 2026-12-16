#!/usr/bin/env python3
"""Generate the main-case children (S21: the kept set only).


Three series on one geometry: growth against flow rate, required bond strength
against the three competing factors, and three demonstration children that
actually come off the wall.

The geometry, mesh, field boundary conditions and initialiser are IMPORTED from
AM2020_mural_geometry_gate rather than transcribed. That gate returned
MURAL_READY twice with identical numbers, so it is the source of truth for this
configuration, and a copy would drift the first time either side changed.
"""

from __future__ import annotations

import json
import math
import re
import shutil
import sys
from pathlib import Path


# Measured on run 20260906-004750: one time directory of this case is 19.5 MB
# of ASCII fields (37 fields, 31360 cells, writePrecision 12). Used only by the
# output budget guard below.
PER_TIME_DIR_GB = 19.5 / 1024.0
OUTPUT_BUDGET_GB = 8.0
# The stopAtClockTime backstop of one session of a Y / wide-series child (was 11 h, one Colab session): 166 h = one Sapelo2 job under --time=7-00:00:00 (168 h) less 0.1 h startup and <= 0.5 h archive, ceiling 166.6 h
# (docket research/investigations/20261211-0956-sapelo2-setup, 20-design.md section 2 (f) and L126, DECISIONS D6). A child that asks for more than 11 h cannot run in a Colab VM: the notebook refuses such a batch (SAPELO2_ONLY_BATCHES).
Y_WALL_BUDGET_MAX_H = 166.0


# S21 section 1.2: the 78 options the solver now runs built in, at the raw
# dictionary token every kept child used (audit rev. 2). The generator
# writes none of them and refuses a control key that names one.
BUILT_IN = {
    'advectReleased': 'yes',
    'beDetRenormalise': 'yes',
    'beFluxConsistentGradU': 'yes',
    'beRelaxBasis': 'networkAbsent',
    'beStretchGradient': 'fluxConsistent',
    'beTermDiagnostic': 'yes',
    'beTraceFreeSource': 'no',
    'blockCoupledLumen': 'eliminate',
    'blockFaceInverse': 'faceAssembled',
    'bondHoldCarrier': 'yes',
    'bondHoldTaper': 'no',
    'clotMechanics': 'yes',
    'constitutiveModel': 'neoHookean',
    'contentModel': 'yes',
    'contentOperator': 'content',
    'contentTransportScheme': 'fct',
    'cplusOrder': 'shared',
    'damageTransport': 'contentPartition',
    'dragDriver': 'legacy',
    'dragOccupancyBasis': 'intrinsic',
    'elasticCoupling': 'implicitTangent',
    'elasticStabilityStiffness': 'tangent',
    'eulerianBrinkman': 'yes',
    'eulerianMaterialFluxIsPhi': 'yes',
    'eulerianSolid': 'yes',
    'explicitStabilityBounds': 'on',
    'faceConsistentElasticForce': 'no',
    'fibreArithmetic': 'fieldUnits',
    'fibreSlack': 'v1',
    'finiteStrain': 'yes',
    'frozenPendingPressure': 'none',
    'fsiAitken': 'no',
    'fsiSweepTrace': 'yes',
    'growthClosure': 'reaction',
    'interfaceDepletionModel': 'none',
    'materialCarrierBlend': 'no',
    'networkDamageProgressive': 'on',
    'networkPressureDamage': 'tensile',
    'networkPressureForce': 'faceGradient',
    'networkPressureModel': 'convexExcess',
    'networkPressureReference': 'deposited',
    'networkRupture': 'fibreRelease',
    'operatorAudit': 'no',
    'operatorLocalisationAudit': 'no',
    'permeabilityModel': 'kozenyCarmanSolid',
    'phaseDeltaBasis': 'content',
    'phaseFieldMaterialVelocity': 'yes',
    'phaseFluidFractionBasis': 'content',
    'phaseForceBasis': 'content',
    'phaseGrowthDriver': 'transfer',
    'phaseIndicatorBasis': 'content',
    'phaseLimiterBasis': 'content',
    'phaseMomentumFluxBasis': 'shared',
    'phaseNormalBasis': 'content',
    'phasePlateletFluxBasis': 'content',
    'phaseWeightBasis': 'content',
    'plateletBindLocalisation': 'interface',
    'plateletCarrierArchive': 'no',
    'plateletContentFormulation': 'yes',
    'plateletContentModel': 'yes',
    'plateletFluxConsistent': 'no',
    'plateletFluxConvention': 'intrinsic',
    'plateletOuterForceReject': 'no',
    'plateletOuterTransactions': 'no',
    'releasedCarrier': 'material',
    'shearEnhancementModel': 'thresholdSaturating',
    'skeletonDiffuseDomain': 'yes',
    'skeletonFloorBasis': 'occupancy',
    'skeletonMomentumForm': 'phaseContinuity',
    'skeletonPressureForce': 'no',
    'skeletonResidualDiagnostic': 'no',
    'skeletonWallFace': 'zeroed',
    'stressFaceTransmission': 'series',
    'stronglyCoupledFSI': 'no',
    'twoVelocitySkeleton': 'yes',
    'unlocalisedPhaseWeightsAccepted': 'no',
    'vnCapEnabled': 'no',
    'wallPatchSplit': 'split',
}


# S21 group C1 (docket 20261005-1621, report 10, probes/se10-s21c1-deleted-keys.txt): the
# 22 phaseClotProperties parameters whose last read the S21 passes deleted. The solver's
# s21DeletedKeys table refuses each by name ("S21: deleted, no effect"), so the generator
# writes none of them and refuses a control key that names one (camel or snake case),
# together with the control keys that only fed them.
DELETED_KEYS = frozenset({
    "releasedAmbientQ", "releasedMaskDilation", "releasedMaskLimit", "releasedMaskSweeps",
    "fsiNormProbeFraction", "fsiOmegaMax", "fsiOmegaMin", "fsiTolerance", "k1",
    "materialCourant", "materialDeltaTMin", "nMaterialFloorSteps", "nFSICorrectors",
    "nSkeletonCorrectors", "nStaggeredCorrectors", "nSkeletonDivergedSteps",
    "skeletonDivergenceGrowth", "operatorAuditEvery", "phi0", "skeletonFixedPointTolerance",
    "skeletonImplicitFactor", "skeletonUsBound",
})
assert len(DELETED_KEYS) == 22 and not DELETED_KEYS & set(BUILT_IN)
# control keys whose only use was to write one of the 22 (pre-S21 create_cases.py)
DELETED_CONTROL_KEYS = {
    "material_courant": "materialCourant",
    "operator_audit_every": "operatorAuditEvery",
    "skeleton_implicit_factor": "skeletonImplicitFactor",
}


CASE = Path(__file__).resolve().parents[1]
# The main case owns its template (S21 section 3): the smoke template with its six
# built-in entries (clotMechanics, shearEnhancementModel, permeabilityModel,
# stronglyCoupledFSI, fsiAitken, fsiSweepTrace) deleted.
TEMPLATE = CASE / "template"
RUNS = CASE / "runs"

MURAL = CASE.parent / "AM2020_mural_geometry_gate"
if not (MURAL / "scripts" / "create_cases.py").is_file():
    raise SystemExit(
        f"create_cases.py: the mural gate is required but missing: {MURAL}"
    )
sys.path.insert(0, str(MURAL / "scripts"))
import create_cases as mural_gen  # noqa: E402
# The Xu dome's signed distance, IMPORTED from the initialiser that writes it,
# so the resolution floors refused here are computed on the very shape Colab
# draws rather than on a transcription of it.
import initialise_cases as mural_init  # noqa: E402
# channel_height(): the EXACT cosine-taper formula apply_throat.py bakes into
# the mesh points after blockMesh. Imported so the free-shell disc's gap to
# the curved top wall can be checked analytically, before blockMesh ever
# runs, against the SAME formula rather than a transcription of it.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import apply_throat  # noqa: E402
# The Y-bifurcation gate's readers (pure python), imported so the generator's read-back of the written 0/ fields uses the assessor's own parser.
sys.path.insert(0, str(Path(__file__).resolve().parent / "y_gate"))




def verify_linear_solvers_exist(
    solution: Path, core_shell: bool, eulerian_solid: bool = False,
    rupture: bool = False, partition: bool = False,
    fibre: bool = False, implicit_tangent: bool = False,
    slack_v1: bool = False,
) -> None:
    """Every field the solver solves must have a linear solver in fvSolution.

    Run 20260814-221530 died after ONE timestep because `shell` -- the
    core/shell material label, a field added in this round -- had no entry in
    `solvers`. Nothing before the run could see it: it type-checks, it
    compiles, the case generates, blockMesh and the initialiser pass, and it
    is a FatalIOError at the first advection solve.

    The cost of missing it is a full Colab session, so it is checked here
    rather than discovered there again. `<name>Final` is checked as well as
    `<name>`, because fvMatrix::solve() appends "Final" on the last PIMPLE
    outer iteration -- an entry for only one of the two fails on the step it
    matters and passes on every other.
    """
    # W is solved whenever plateletContentFormulation is on. Added to this
    # list at the same time as the field itself -- the two previous fields to
    # miss it, `shell` and `be`, each cost a full Colab session.
    required = ["p", "U", "c", "w", "Wp", "Dg", "Us"]
    if core_shell:
        required.append("shell")
    # `be` is the field the Eulerian formulation solves, and it went missing
    # the same way `shell` did. Run 20260817-210800: stage3_xu_eul died after
    # one timestep on "keyword be is undefined in dictionary
    # .../fvSolution/solvers". This function existed precisely to stop that and
    # did not, because the new field was added to the solver and not to this
    # list. Derived from the child's own flag now, so it cannot be forgotten
    # again for the next field the same way.
    required.append("be")
    # The Stage 1 content model solves two more fields. Added here at the same
    # time as the fields themselves, which is the step that was missed for
    # both `shell` and `be`. They are declared unconditionally in the template,
    # so this is a belt-and-braces check rather than a conditional one.
    required += ["thetaC", "thetaH"]
    # S10: the deposited reference content. Added in the same edit as the
    # field, which is the step `shell` and `be` each missed.
    required += ["thetaNetRef"]
    # S33 F2: the damage history H, transported with the content. Its absence
    # is a FatalIOError at the first H solve (design 2026-11-18-S33 2.2); the
    # entry is in the template, and a template that loses it is refused here.
    required.append("H")
    # S14: the rupture label, solved only under network_rupture
    # criticalStretch -- added in the same edit as the field, the step
    # `shell` and `be` each missed.
    required.append("ruptured")
    # S16: the damage partition, solved (once damage exists) under
    # damage_transport contentPartition -- added in the same edit as the
    # fields.
    required += list(S16_PARTITION_FIELDS)
    # S17: the pending fibre's contents under fibreRelease, and the Vs
    # predictor under implicitTangent -- added in the same edit as the
    # solves.
    required += list(S17_FIBRE_FIELDS)
    required.append("Vs")
    # S17b A1: V1's taut share
    required += list(S17B_FIBRE_FIELDS)

    text = solution.read_text()
    missing = [
        name
        for base in required
        for name in (base, base + "Final")
        if not re.search(rf"(?m)^\s*{re.escape(name)}\s*\{{", text)
    ]
    if missing:
        raise ValueError(
            f"{solution}: no linear solver declared for {', '.join(missing)}. "
            "The solver will abort with a FatalIOError at the first solve of "
            "that field. Add it to the `solvers` block of the template."
        )


def verify_platelet_carrier_scheme(schemes: Path) -> None:
    """The Wp equation must have NO div entry, and c's must be capturable.

    This check previously required div(phiReleased,Wp) to be token-identical to
    div(phiReleased,c). That was necessary and NOT sufficient, and believing it
    was sufficient cost three Colab runs. vanLeer weights are a function of the
    transported field, so identical scheme strings on one shared flux still
    assembled different matrices -- run 20260822-103655 measured |Wp - q| =
    2.27e-04 under vanLeer against 5.85e-12 under field-independent linear
    weights, with every source term zero and Wp initialised equal to q.

    The Wp equation now reuses c's captured face weights, so a
    div(phiReleased,Wp) entry controls nothing. It is refused rather than
    ignored: inert config that looks live gets tuned by someone expecting an
    effect. The solver refuses it too; this check is here because the solver's
    refusal costs a Colab round trip and this one costs nothing.
    """
    text = schemes.read_text()

    if re.search(r"(?m)^\s*div\(phiReleased,Wp\)\s", text):
        raise ValueError(
            f"{schemes}: div(phiReleased,Wp) is present but is no longer used. "
            f"The platelet content equation reuses the face weights of "
            f"div(phiReleased,c). Remove the entry -- leaving it implies a "
            f"control that does not exist."
        )

    m = re.search(r"(?m)^\s*div\(phiReleased,c\)\s+([^;]+);", text)
    if not m:
        raise ValueError(
            f"{schemes}: no divScheme for div(phiReleased,c). divSchemes "
            f"declares `default none`, so this is a FatalIOError at the first "
            f"solve -- and the Wp equation captures its weights from this "
            f"entry, so without it there is nothing to transport Wp with."
        )

    tokens = m.group(1).split()
    if tokens[:2] != ["bounded", "Gauss"]:
        raise ValueError(
            f"{schemes}: div(phiReleased,c) must be spelled "
            f"`bounded Gauss <limiter>`; the solver consumes those two tokens "
            f"to reach the interpolation scheme whose weights the Wp equation "
            f"reuses.\n  found: {' '.join(tokens)}\n"
            f"`bounded` is not decorative -- phiReleased is deliberately not "
            f"solenoidal."
        )


def replace_entry(path: Path, key: str, value: object) -> None:
    text = path.read_text()
    updated, count = re.subn(
        rf"(?m)^(\s*{re.escape(key)}\s+(?:\[[^\]]+\]\s+)?)[^;]+;",
        lambda m: f"{m.group(1)}{value};", text, count=1,
    )
    if count != 1:
        raise ValueError(f"{path}: expected exactly one {key}")
    path.write_text(updated)


def add_or_replace_entry(path: Path, key: str, value: object) -> None:
    text = path.read_text()
    if re.search(rf"(?m)^\s*{re.escape(key)}\s+", text):
        replace_entry(path, key, value)
        return
    path.write_text(text.rstrip("\n") + f"\n\n{key} {value};\n")















S13_SWITCHES = (
    ("network_pressure_weight", "networkPressureWeight",
     ("networkPresence", "contentRatio")),
)








S15_SWITCHES = (
    ("material_label_basis", "materialLabelBasis",
     ("transportedLabel", "contentComposition")),
)





# The damage partition's three fields (solver: thetaIntact_, thetaPending_,
# thetaBroken_). Each needs a linear solver under contentPartition.
S16_PARTITION_FIELDS = ("thetaIntact", "thetaPending", "thetaBroken")






# The Vs predictor's linear solver under implicitTangent: the matrix is an
# M-matrix but asymmetric (bounded upwind convection), so a symmetric-only
# solver is refused (design section 4). The first is the default.
S17_VS_SOLVERS = ("smoothSolver", "PBiCGStab")
# The pending fibre's carried contents (solver thetaPendingB_, thetaPendingP_),
# each needing a linear solver under fibreRelease.
S17_FIBRE_FIELDS = ("thetaPendingB", "thetaPendingP")




# Scheduling metadata, read only by scripts/check_notebook_batch_selector.py:
# it says why a defined child is not run by any BATCHES entry. It is never
# configuration, so no parent check compares it (S21 P2, 2026-10-06).
_SCHEDULING_KEYS = frozenset({"not_scheduled_because"})


def _flat_diff(a: dict, b: dict, prefix: str = "") -> set:
    out = set()
    for k in set(a) | set(b):
        if not prefix and k in _SCHEDULING_KEYS:
            continue
        path = prefix + k
        va, vb = a.get(k), b.get(k)
        if isinstance(va, dict) and isinstance(vb, dict):
            out |= _flat_diff(va, vb, path + ".")
        elif va != vb:
            out.add(path)
    return out




# V1's taut share, a new predictor field under fibre_slack v1.
S17B_FIBRE_FIELDS = ("thetaTaut",)
# Design section 8 amendment a: under fibre_slack v1 the pending content
# (thetaPending), its taut share (thetaTaut) and the fibre's two passengers
# (thetaPendingB = C_B, thetaPendingP = q_P), and each Final, run ONE
# identical fixed-sweep entry (the solver refuses anything else). The same
# matrix and the same sweep count make theta_T <= theta_P exact and keep
# C_B/theta_T and q_P/theta_T exact convex combinations (red team 16).
# Three sweeps: >= batch 58's maximum at every G under `$c` (red-team-16-
# p2-iterations.out.txt: em67 672 of 1062 non-trivial P2 solves at 3).
S17B_FIXED_SWEEPS = 3
S17B_FIXED_SWEEP_ENTRY = (
    "{ solver smoothSolver; smoother symGaussSeidel; tolerance 0; relTol 0; "
    f"minIter {S17B_FIXED_SWEEPS}; maxIter {S17B_FIXED_SWEEPS}; }}")










# S18p, the em76 attribution probe (2026-10-01): research/designs/2026-10-01-
# S18p-em76-attribution-probe.md, rev. 2 (concept APPROVED by Alireza
# 2026-10-01, docket research/investigations/20261001-2159-run223505-s18-
# em76-tear/). LOG-ONLY. (child key, dictionary key, accepted values); the
# first is S18 as built, and is never written.
S18P_SWITCHES = (
    ("proj_site_log", "projSiteLog", ("no", "yes")),
)
# Design section 4: each child is em76 with proj_site_log yes, plus at most
# one S18 switch reverted (em72's value, or the key removed so the solver
# default applies). Checked on the CONTROLS entries, for every build.
S18P_PARENT_PAIRS = (
    ("em78_G4_s18p_ctl", "em76_G4_s18", {"proj_site_log"}, set()),
    ("em79_G4_s18p_Cnp", "em76_G4_s18",
     {"proj_site_log", "network_pressure_weight"}, set()),
)




def s18p_parent_check(children: dict) -> None:
    """S18p section 4 on the CONTROLS entries: each child differs from em76
    only in its named keys, and in each of them."""
    for ctl, ref, switches, run in S18P_PARENT_PAIRS:
        if ctl not in children:
            continue
        if ref not in children:
            raise ValueError(
                f"S18p parent check: {ctl}'s parent {ref} is missing from "
                f"the controls.")
        got = _flat_diff(children[ctl], children[ref])
        extra = sorted(got - (switches | run | {"child_id", "expectation"}))
        if extra:
            raise ValueError(
                f"S18p parent check: {ctl} differs from {ref} in "
                f"{', '.join(extra)} -- beyond its named keys "
                f"{', '.join(sorted(switches))} (S18p design section 4).")
        missing = sorted(switches - got)
        if missing:
            raise ValueError(
                f"S18p parent check: {ctl} does not differ from {ref} in its "
                f"named key {', '.join(missing)}.")






# S19, the block-coupled step (2026-10-04): research/designs/2026-10-03-S19-
# block-coupled-step.md, rev. 4, APPROVED by Alireza 2026-10-04 (docket
# research/investigations/20261003-0205-np-block-coupled-solve/). (child key,
# dictionary key, accepted values); the first is the shipped behaviour and an
# absent key means it, so every earlier dictionary is identical. tau_v_s is
# networkViscosityTau (s), read only under network_viscosity kelvinVoigt.
S19_SWITCHES = (
    ("momentum_pressure_coupling", "momentumPressureCoupling",
     ("segregated", "blockCoupled")),
    ("network_viscosity", "networkViscosity", ("none", "kelvinVoigt")),
)
S19_KEYS = ("momentum_pressure_coupling", "network_viscosity", "tau_v_s")

# S22 (research/designs/2026-10-07-S22-pardiso-block-solver.md rev. 2.1,
# APPROVED by Alireza 2026-10-07), sections 2.4-2.6 and 4: the block step's
# linear solver. (child key, dictionary key); written ONLY when the child
# names them, so every earlier dictionary is byte-identical and an absent key
# is the solver's default (blockLinearSolver pardiso, blockSolverThreads 0,
# blockSolverReproducible true). The solver refuses all three outside
# blockCoupled (S22 section 4); this generator refuses the same, and the one
# combination the solver leaves silently inert (blockSolverReproducible under
# umfpack, solver-engineer report 04 hand-off).
S22_BLOCK_SOLVERS = ("pardiso", "umfpack")
S22_KEYS = (
    ("block_linear_solver", "blockLinearSolver"),
    ("block_solver_threads", "blockSolverThreads"),
    ("block_solver_reproducible", "blockSolverReproducible"),
)
# A child that runs on another solver LIBRARY than the package's own (S22 section 7
# arm A0, BATCH 71; S23 section 7 arm (1'), BATCH 72). The runner compiles the named
# tag into a SEPARATE FOAM_USER_LIBBIN (run_main_case_colab.py --p2prime-solver /
# --s22-solver); the generator writes runs/<child>/child.env, which Allrun sources
# inside the child's subshell before foamRun and which prepends that directory to
# LD_LIBRARY_PATH. It is never a dictionary key. name -> (the environment variable the
# runner exports, what the library is, the design section that asks for it).
#   "baseline" (S25 section 7, B76-OFF-A; tag release-e2a57db1 = digest-6758ccf99eb4, the release BEFORE S25): the
#   do-nothing control binary. Unlike s22 and p2prime it IS the S23 build (R3 required, sensitivity_limit and
#   volumetric_tear_ratio read), so s23_build_refusal treats it as one; like them it predates S25, so it never reads
#   timeScale or the LT keys (S25_TIME_SCALE_UNIT_LIBRARIES, S25_LT_UNREAD_LIBRARIES). The dictionaries are the S25 build's,
#   timeScale included: the baseline source has no read of it and no key-iterating refusal (docket 20261010-0056 report 11).
SOLVER_LIBRARIES = {
    "p2prime": ("PHASE_CLOT_P2PRIME_LIBBIN", "P2-prime", "S22 section 7, arm A0"),
    "s22": ("PHASE_CLOT_S22_LIBBIN", "S22 reference", "S23 section 7, arm (1')"),
    "baseline": ("PHASE_CLOT_BASELINE_LIBBIN", "baseline (release-e2a57db1)", "S25 section 7, B76-OFF-A"),
    # S26.1 (BATCH 85, S3 and S3_DRY; design 2026-10-18 rev. 2.2): the S26 release (126d7e91, tag digest-63ebce1105e6), the control the transient bound is measured against. Unlike the
    # three above it READS timeScale, the LT keys and beAccuracyEpsilon, so it is in none of S25_TIME_SCALE_UNIT_LIBRARIES, S25_LT_UNREAD_LIBRARIES and S26_UNREAD_LIBRARIES; it IS the
    # S23 build (R3 required), so s23_build_refusal treats it as one.
    "s26": ("PHASE_CLOT_S26_LIBBIN", "S26 reference (release-126d7e91)", "S26.1 section 5, BATCH 85 control S3"),
    # S37 run 1 (BATCH 95; design 2026-11-21-S37-continuous-skeleton-lumen-transition.md rev. 2, D8.2): the shipped arm of every S37 control (B_FREE, B_FREE_3373, START_B) runs release ee3551ab (the S36 release, tag
    # digest-432d150d213f), the binary BATCH 94 ran. Like s26 it READS timeScale, the LT keys and beAccuracyEpsilon (it is in none of the three unread tables) and IS the S23 build. It is NOT the "baseline" library,
    # which is release-e2a57db1 and predates S25: reusing that name would put the S37 control under refusals that are true only of the older binary.
    "s36": ("PHASE_CLOT_S36_LIBBIN", "S36 reference (release-ee3551ab)", "S37 design rev. 2 section 7, BATCH 95 shipped arms"),
    # S40 gate G40-6 (BATCH 98; design 2026-11-26-S40-cleanup-toward-3d.md Amendment 1): the reference arm is release ce33af99 (tag digest-2d2108224161), the build BATCH 97 ran and the one S40 is compared against digit
    # for digit. It READS timeScale, the LT keys and beAccuracyEpsilon and IS the S23 build, like s26 and s36; a NEW name, because s36 is release ee3551ab (the older binary).
    "s37": ("PHASE_CLOT_S37_LIBBIN", "S37 reference (release-ce33af99)", "S40 design Amendment 1, BATCH 98 reference children S40_REF_A and S40_REF_B"),
    # S47 digit gate (BATCH 107; design 2026-12-05-S47-step-cost-savings-and-benchmark.md section 6): the two binaries that run beside the S47 build in ONE session. s46 = release 8296be69 (tag digest-9a1d7ed6d67e, the binary BEFORE S47): arms
    # S47_GA and S47_GC. s45 = release e8ed9d27 (tag digest-41da4ec1d358, the binary before S46): arm S47_G0, which closes the torn-face limit of Gate 2b. Both READ timeScale, the LT keys and beAccuracyEpsilon and ARE the S23 build.
    "s46": ("PHASE_CLOT_S46_LIBBIN", "S46 reference (release-8296be69)", "S47 design section 6, BATCH 107 arms S47_GA and S47_GC"),
    "s45": ("PHASE_CLOT_S45_LIBBIN", "S45 reference (release-e8ed9d27)", "S47 design section 6, BATCH 107 arm S47_G0"),
    # S46 stage 2 cost gate (BATCH 109; design 2026-12-06-S46-stage2-fibre-network-production.md section 10.1): s47 = release 34e5121e (tag digest-798b49327095, the S47 release the stage-2 binary is built from), the binary that runs beside the stage-2 build in
    # ONE session: arm S48_A0 (the fibre-network law as built, 10 steps) and arm S48_B0P (today's law, 40 steps; rule C-T). It READS timeScale, the LT keys and beAccuracyEpsilon and IS the S23 build, like s46 and s45.
    "s47": ("PHASE_CLOT_S47_LIBBIN", "S47 reference (release-34e5121e)", "S46 stage 2 design section 10.1, BATCH 109 arms S48_A0 and S48_B0P"),
}
# The libraries that run the S23 build's physics (the S23 refusals apply to a child pinned to one of these as to an unpinned child).
S23_BUILD_LIBRARIES = (None, "baseline", "s26", "s36", "s37", "s46", "s45", "s47")
SOLVER_LIBRARY_FILE = "libphaseClotAxisymmetricFluid.so"


def solver_library_env(name: str) -> str:
    """The text of runs/<child>/child.env for solver_library `name`. For p2prime it is
    byte-for-byte what BATCH 71 wrote (checked against the pre-B72 generator). For every
    library: an UNSET or EMPTY path is refused with `return 97`. For s22 a path that does not
    hold the library file is refused too, with `return 98` (the p2prime text is frozen)."""
    var, label, where = SOLVER_LIBRARIES[name]
    text = (
        f"# Written by create_cases.py for solver_library {name} ({where}).\n"
        "# Sourced by Allrun inside this child's subshell, before foamRun. `return` (not\n"
        "# `exit`) so Allrun can record the refusal and skip the solve.\n"
        f'if [ -z "${{{var}:-}}" ]; then\n'
        f'    echo "child.env: {var} is empty: the {label} library was not built;'
        f' refusing to run this child on the {"S22" if name == "p2prime" else label} library" >&2\n'
        "    return 97\n"
        "fi\n"
    )
    if name != "p2prime":
        text += (
            f'if [ ! -f "${{{var}}}/{SOLVER_LIBRARY_FILE}" ]; then\n'
            f'    echo "child.env: ${{{var}}} holds no {SOLVER_LIBRARY_FILE}: the {label} library was not built;'
            f' refusing to run this child on another library" >&2\n'
            "    return 98\n"
            "fi\n"
        )
    text += f'export LD_LIBRARY_PATH="${{{var}}}${{LD_LIBRARY_PATH:+:${{LD_LIBRARY_PATH}}}}"\n'
    return text


def s22_key_refusal(child: dict) -> None:
    """S22 section 4 on the CONTROLS entry, for EVERY child (the solver
    refuses each of these at construction; a child carrying one would abort
    on Colab, or run with the key silently inert)."""
    cid = child["child_id"]
    named = [k for k, _d in S22_KEYS if k in child]
    block = str(child.get("momentum_pressure_coupling", "segregated")) == "blockCoupled"
    if named and not block:
        raise ValueError(
            f"{cid}: {', '.join(named)} is read only under "
            f"momentum_pressure_coupling blockCoupled; under segregated the key "
            f"would be silently inert (S22 section 4).")
    if "block_linear_solver" in child:
        _s = child["block_linear_solver"]
        if not isinstance(_s, str) or _s not in S22_BLOCK_SOLVERS:
            raise ValueError(
                f"{cid}: block_linear_solver {_s!r} is not one of "
                f"{', '.join(S22_BLOCK_SOLVERS)} (S22 section 4).")
    if "block_solver_threads" in child:
        _n = child["block_solver_threads"]
        if isinstance(_n, bool) or not isinstance(_n, int) or _n < 0:
            raise ValueError(
                f"{cid}: block_solver_threads {_n!r} must be an integer >= 0 "
                f"(0 = MKL_NUM_THREADS, else the physical cores, under pardiso; "
                f"OpenBLAS untouched under umfpack; S22 section 4).")
    if "block_solver_reproducible" in child:
        _r = child["block_solver_reproducible"]
        if not isinstance(_r, bool):
            raise ValueError(
                f"{cid}: block_solver_reproducible {_r!r} must be true or false "
                f"(S22 section 4).")
        if child.get("block_linear_solver", "pardiso") == "umfpack":
            raise ValueError(
                f"{cid}: block_solver_reproducible is MKL's conditional-numerical-"
                f"reproducibility switch; under block_linear_solver umfpack it would "
                f"be silently inert (S22 section 2.6).")
    if "be_div_scheme" in child:
        raise ValueError(
            f"{cid}: be_div_scheme is refused: since S39 (design 2026-11-24-S39-be-transport-"
            f"strict-bounds sec. 3) the solver builds the be convection in code and reads no "
            f"div(phi,be) entry, so the key would be silently inert; a pre-S39 library keeps "
            f"Gauss upwind from the template.")
    if "solver_library" in child:
        _l = child["solver_library"]
        if not isinstance(_l, str) or _l not in SOLVER_LIBRARIES:
            raise ValueError(
                f"{cid}: solver_library {_l!r} is not one of "
                f"{', '.join(SOLVER_LIBRARIES)} (S22 section 7).")
        if _l == "p2prime" and (child.get("block_linear_solver") != "umfpack" or any(
                k in child for k in ("block_solver_threads", "block_solver_reproducible"))):
            raise ValueError(
                f"{cid}: solver_library p2prime runs the P2-prime solver, which has "
                f"only UMFPACK and ignores the S22 keys: the child must name "
                f"block_linear_solver umfpack and no other S22 key, or the key "
                f"would be silently inert (S22 section 7, arm A0).")


# S23 (design 2026-10-07-S23-torn-network-debris rev. 3, section 2.6 and 4): the one
# parameter, R_c, the volumetric tear ratio of the terminal event (default 21.95 in the
# solver). (child key, dictionary key); written ONLY when the child names it, so every
# earlier dictionary is byte-identical and an absent key is the solver's default.
S23_KEYS = (("volumetric_tear_ratio", "volumetricTearRatio"),)


def s23_key_refusal(child: dict) -> None:
    """S23 section 4 on the CONTROLS entry, for EVERY child. The solver refuses a
    volumetricTearRatio that is not finite or is <= 1 (FatalError before step 1); a child
    carrying one would abort on Colab, so the generator refuses the same. The solver's
    second refusal (the key outside a fibreRelease build) cannot be reached: S21 built
    fibreRelease in (solver-engineer report 12, finding 6), so there is nothing to refuse.
    The key is also refused on a child that runs the S22 reference library, which does not
    read it (it would be silently inert)."""
    cid = child["child_id"]
    if "volumetric_tear_ratio" not in child:
        return
    _r = child["volumetric_tear_ratio"]
    if isinstance(_r, bool) or not isinstance(_r, (int, float)):
        raise ValueError(
            f"{cid}: volumetric_tear_ratio {_r!r} must be a number "
            f"(R_c, the volumetric tear ratio; S23 section 4).")
    if not math.isfinite(_r):
        raise ValueError(
            f"{cid}: volumetric_tear_ratio {_r!r} must be finite and exceed 1 "
            f"(S23 section 4: the solver refuses a non-finite R_c).")
    if not _r > 1:
        raise ValueError(
            f"{cid}: volumetric_tear_ratio {_r!r} must be finite and exceed 1 "
            f"(S23 section 4: the solver refuses R_c <= 1).")
    if child.get("solver_library") == "s22":
        raise ValueError(
            f"{cid}: volumetric_tear_ratio is read only by the S23 solver; "
            f"solver_library s22 runs the S22 reference library, so the key would be "
            f"silently inert (S23 section 7, arm (1')).")


# S23 rev. 4.1 (design 2026-10-07-S23-torn-network-debris section 13.2 items 4 and 5, APPROVED by
# Alireza 2026-10-07): R3 (network viscosity) is REQUIRED on the S23 build, because it is the term
# that holds the fringe (H-Keff, report 18) and fibrin's tan delta is 0.67-4.7 (S24 physics 02), so
# R3-off is the tan delta -> 0 sensitivity limit and not physics. The solver mirrors these with
# FatalError before step 1 (solver-engineer report 24, R1-R4 and the marker-with-kelvinVoigt
# refusal); this generator is the only place that bounds WHICH child may carry the marker.
#   * "the S23 build" is a child with NO solver_library key (the package solver). A child pinned to
#     solver_library s22 or p2prime runs another library and keeps the physics of its earlier runs;
#   * network_viscosity none (or absent: the dictionary default is none) is refused, except on the
#     one labelled sensitivity child, which must carry sensitivity_limit "tanDelta0" (the solver
#     writes it as `sensitivityLimit tanDelta0;`);
#   * the marker is refused on any other child, with kelvinVoigt, with any other value, and on a
#     child that runs another library (the key would be silently inert there);
#   * kelvinVoigt needs an explicit tau_v_s, and tau_v_s >= 5e-4 s. The comparison is the solver's
#     own `!(tau >= 5e-4)`: 5e-4 and 0.0005 are the same double and are accepted; 4.99e-4 is not.
#     The solver's default 2.5e-4 s is below the physics-assured 5e-4 and 1.5e-3 s.
S23_SENSITIVITY_CHILD = "S23v_G4_nor3"
S23_SENSITIVITY_VALUES = ("tanDelta0",)
S23_TAU_V_FLOOR_S = 5e-4


# S25 section 2F (research/designs/2026-10-10-S25-arteriole-bundle.md rev. 2, APPROVED by Alireza
# 2026-10-10; numerics 01 Q4): TIME-UNIT SCALING. time_scale is S_t = t_sim/t_phys and is REQUIRED on
# every child (no default: a missing key is refused here, and the solver FatalErrors on a missing
# timeScale where a physical-time consumer is active). tau_v_s and network_release_time_s stay in
# PHYSICAL seconds in the controls; the dictionary carries S_t times them, and the tau_v floor is the
# solver's own `timeScale*5e-4`. A legacy child states 1.0 and its numbers do not move (x*1.0 == x).
# The solver libraries that predate S25 (solver_library s22, p2prime) never read timeScale, so a
# non-unit value there would be silently inert and is refused.
S25_TIME_SCALE_UNIT_LIBRARIES = ("s22", "p2prime", "baseline")
# S25 section 2C (numerics 01 finding 5, Q1(d)): every generated controlDict writes 17 significant
# digits, the round-trip-exact width of a double. At 12 a restored field carries ~5e-13 relative noise
# and the first step of a restart starts from that seed. The bytes grow by AT MOST 27.4% (measured on
# D75's 0.04/: 1,609,206 of 2,254,528 numeric tokens have >= 11 significant digits, +5 characters each,
# over 29,334,195 bytes; a token that is already short does not grow), so the output budget guard below
# prices a time directory at that factor.
S25_WRITE_PRECISION = 17
S25_WRITE_PRECISION_BYTES_FACTOR = 1.274


def restart_contract_refusal(control: Path, child_id: str) -> None:
    """S25 section 2C on the WRITTEN controlDict, for every child: the generator starts a child with
    `startFrom startTime` (restart_driver.py edits it to name the last full write) and never with
    latestTime, which after an unclean stop lands on a frame directory that holds no w (MUST_READ), and
    every controlDict is at writePrecision S25_WRITE_PRECISION. Read back from the file, not from the
    constants that wrote it."""
    text = re.sub(r"//[^\n]*", "", control.read_text())
    started = re.findall(r"(?m)^\s*startFrom\s+([^;\s]+)\s*;", text)
    if started != ["startTime"]:
        raise ValueError(
            f"{child_id}: controlDict startFrom {started!r}: a child starts from startTime; latestTime would "
            f"restart from a frame directory that holds no w (S25 section 2C; restart_driver.py names the "
            f"last full write).")
    precision = re.findall(r"(?m)^\s*writePrecision\s+([^;\s]+)\s*;", text)
    if precision != [str(S25_WRITE_PRECISION)]:
        raise ValueError(
            f"{child_id}: controlDict writePrecision {precision!r}, not {S25_WRITE_PRECISION} "
            f"(S25 section 2C).")


def time_scale_of(child: dict) -> float:
    """S_t of a CONTROLS entry, validated. Raises (ValueError) when the key is missing, is not a
    number, is not finite or is not positive. Every writer and checker of a physical time reads it
    through here, so there is exactly one reading."""
    cid = child.get("child_id", "?")
    if "time_scale" not in child:
        raise ValueError(
            f"{cid}: time_scale is missing. Every child states S_t = t_sim/t_phys explicitly "
            f"(a legacy series states 1.0); there is no default, because the solver's networkReleaseTime "
            f"and networkViscosityTau are physical seconds that scale with it (S25 section 2F).")
    _s = child["time_scale"]
    if isinstance(_s, bool) or not isinstance(_s, (int, float)) or not math.isfinite(_s) or not _s > 0:
        raise ValueError(
            f"{cid}: time_scale {_s!r} must be a finite number > 0 (S_t = t_sim/t_phys; S25 section 2F).")
    return float(_s)


def s25_gamma_written(physical_1_s: float, time_scale: float) -> float:
    """S25 section 12 item 3 (rev. 2.1): gammaLow and gammaHigh are PHYSICAL shear rates (1/s: the Shankar 2022
    shear-enhancement ramp of adhesionSpeed = k0*enh, read at the solver's gammaLow/gammaHigh sites), so in a
    dictionary whose time is S_t times physical they are phys/S_t. S_t = 1.0 returns the controls value itself
    (no division), so every legacy dictionary is unchanged to the byte."""
    return physical_1_s if time_scale == 1.0 else physical_1_s / time_scale


def s25_gamma_refusal(props: Path, child_id: str, growth: dict, time_scale: float) -> None:
    """S25 section 12 item 3, on the WRITTEN dictionary (read back, not from the expression that wrote it): a
    child at S_t != 1 whose gammaLow or gammaHigh is the physical value, or any other number than phys/S_t,
    is refused. They are inert at k0 = 0 and would therefore pass every other check unscaled, then move the
    enhancement ramp by a factor S_t the day k0 > 0 (the 5a children)."""
    text = re.sub(r"//[^\n]*", "", props.read_text())
    for key, controls_key in (("gammaLow", "gammaLow_1_s"), ("gammaHigh", "gammaHigh_1_s")):
        written = re.findall(rf"(?m)^\s*{key}\s+([^;\s]+)\s*;", text)
        if len(written) != 1:
            raise ValueError(f"{child_id}: {key} is written {len(written)} times in phaseClotProperties, not once "
                             f"(S25 section 12 item 3).")
        want = s25_gamma_written(float(growth[controls_key]), time_scale)
        try:
            got = float(written[0])
        except ValueError:
            got = float("nan")
        if got != want:
            raise ValueError(
                f"{child_id}: {key} {written[0]} is not the physical {growth[controls_key]!r} 1/s divided by "
                f"time_scale {time_scale!r} (= {want!r}): a shear rate is 1/time, so it scales as 1/S_t "
                f"(S25 section 12 item 3).")


def s25_time_scale_refusal(child: dict) -> None:
    """S25 section 2F on the CONTROLS entry, for EVERY child."""
    _s = time_scale_of(child)
    _lib = child.get("solver_library")
    if _lib in S25_TIME_SCALE_UNIT_LIBRARIES and _s != 1.0:
        raise ValueError(
            f"{child['child_id']}: time_scale {_s!r} on solver_library {_lib}: that library predates S25 "
            f"and never reads timeScale, so the scaling would be silently inert; a child pinned to it "
            f"states time_scale 1.0 (S25 section 2F).")


# S25 build 2 (design 2026-10-10-S25 sections 2A, 3A, 5; solver-engineer report 07): the Valanis-Landel trilinear law (LT)
# as a per-child OPTION. Child keys (all optional; an absent skeleton_law is the shipped law and nothing is written, so every
# earlier dictionary is byte-identical):
#   skeleton_law            "shipped" | "valanisLandelTrilinear"          -> skeletonLaw
#   skeleton_law_coeffs     {"E1_pa","E2_pa","D1","D2","kappa"}, all five  -> skeletonLawCoeffs {E1 E2 D1 D2 kappa}
#                           (E1, E2 in Pa; D1, D2, kappa dimensionless). Read ONLY under LT. S42 (design 2026-11-29-S42
#                           sections 7, 9): plus {"E2t_pa","D1t","D2t"}, all three or none -> E2t D1t D2t, the tension branch
#                           (none: the odd extension, the dictionary byte-identical to before S42).
#   elastic_courant_modulus "constant" | "tangent"                        -> elasticCourantModulus
#                           (the solver's default is tangent under LT; the generator WRITES it under LT so the dictionary
#                           states the wave-CFL modulus; "tangent" under the shipped law is refused: it would move the wave
#                           CFL off G0 and break F1)
# G and networkPressureCoeff are DERIVED from E1 and kappa, each from ONE float: G = 0.5*E1 and networkPressureCoeff = kappa.
# The solver holds ONE modulus G0 = E1/2 and K0 = kappa*G0 = networkPressureCoeff*gD*G at s'(1), and refuses G != E1/2 and
# networkPressureCoeff != kappa exactly (.C: "G must be stated and equal E1/2", "networkPressureCoeff must be stated and equal
# skeletonLawCoeffs kappa"). A child that also states G_pa or network_pressure_coeff is accepted only when it equals the derived
# value exactly (a second copy of one number); the written value is the derived one either way. Halving is exact in binary, and
# repr() of a float round-trips, so the solver's `!=` sees the same double.
S25_LT = "valanisLandelTrilinear"
# S46 (design 2026-12-04-S46-fibre-network-volume-law.md section 9 G1, G2): the fibre-network law. It reads the SAME skeletonLawCoeffs block as LT (E1 E2 D1 D2 kappa, and the
# S42 tension three), and skeletonLawCoeffs.kappa IS its packing stiffness (no new key). Every site that gates on "the law is tabled" therefore takes either name (s25_is_lt),
# and an unknown name is refused below by S25_SKELETON_LAWS.
S25_FN = "fibreNetwork"
S25_TABLED_LAWS = (S25_LT, S25_FN)
S25_SKELETON_LAWS = ("shipped", S25_LT, S25_FN)
S25_LT_COEFFS = (("E1_pa", "E1"), ("E2_pa", "E2"), ("D1", "D1"), ("D2", "D2"), ("kappa", "kappa"))
S42_LT_TENSION = (("E2t_pa", "E2t"), ("D1t", "D1t"), ("D2t", "D2t"))
S25_COURANT_MODULI = ("constant", "tangent")
S25_LT_CHILD_KEYS = ("skeleton_law", "skeleton_law_coeffs", "elastic_courant_modulus")
# solver_library pins that predate build 2 (they never read these keys)
S25_LT_UNREAD_LIBRARIES = ("s22", "p2prime", "baseline")


def s25_is_lt(child: dict) -> bool:
    """A tabled law: LT or (S46) fibreNetwork. The name kept: ~20 sites test it."""
    return child.get("skeleton_law", "shipped") in S25_TABLED_LAWS


def s25_lt_pairs(c: dict) -> tuple:
    """(controls key, dictionary key) of a skeleton_law_coeffs block: the five, plus S42's three when all three are present."""
    return S25_LT_COEFFS + (S42_LT_TENSION if all(ck in c for ck, _dk in S42_LT_TENSION) else ())


def s25_lt_coeffs(child: dict) -> dict:
    """The LT numbers of a CONTROLS entry as floats keyed by the dictionary names (E1 E2 D1 D2 kappa, and S42's E2t D1t D2t when named)."""
    c = child["skeleton_law_coeffs"]
    return {dk: float(c[ck]) for ck, dk in s25_lt_pairs(c)}


def s42_lt_admissibility(k: dict) -> str | None:
    """S42 section 9 item 3, the solver's skeletonLawKernel::admissibility on the dictionary numbers k (E1 E2 D1 D2 E2t D1t D2t): on l in [0.02, 3], step 1e-3, the
    first of tauHat' <= 0, l tauHat' - tauHat <= 0, a principal shear-wave c^2 <= 0 at the uniaxial state (l, l^-1/2, l^-1/2), as words; None when admissible."""
    e1, e2, d1, d2 = 2.0, 2.0 * k["E2"] / k["E1"], k["D1"], k["D2"]
    e2t, d1t, d2t = 2.0 * k["E2t"] / k["E1"], k["D1t"], k["D2t"]
    pq = (e2 - e1) / (2.0 * (d2 - d1))
    qq = e1 - 2.0 * d1 * pq
    rq = e1 * d1 - qq * d1 - pq * d1 * d1
    pt = (e2t - e1) / (2.0 * (d2t - d1t))
    qt = e1 - 2.0 * d1t * pt
    rt = e1 * d1t - qt * d1t - pt * d1t * d1t
    gq, gt = pq * d2 * d2 + qq * d2 + rq, pt * d2t * d2t + qt * d2t + rt
    hi = (1.0 - d2, 1.0 - d1, 1.0 + d1t, 1.0 + d2t)
    abc = ((-e2 * (1.0 - d2) - gq, e2, 0.0), (-(pq + qq + rq), 2.0 * pq + qq, -pq), (-e1, e1, 0.0),
           (pt - qt + rt, qt - 2.0 * pt, pt), (gt - e2t * (1.0 + d2t), e2t, 0.0))

    def seg(x):
        return abc[sum(h <= x for h in hi)]

    def tau(x):
        a, b, c = seg(x)
        return a + b * x + c * x * x

    def dd1(a, b):          # tauHat[a, b] (the confluent limit tauHat' at a = b)
        if a == b:
            _a, bb, c = seg(a)
            return bb + 2.0 * c * a
        return (tau(b) - tau(a)) / (b - a)
    for n in range(2981):
        l = 0.02 + 1e-3 * n
        _a, b, c = seg(l)
        tp = b + 2.0 * c * l
        if not tp > 0:
            return f"tauHat' = {tp!r} <= 0 first at l = {l:.3f}"
        if not l * tp - tau(l) > 0:
            return f"l tauHat' - tauHat (= l^2 w'') = {l * tp - tau(l)!r} <= 0 first at l = {l:.3f}"
        s = (l, l ** -0.5, l ** -0.5)
        for i in range(3):
            for j in range(3):
                if i != j and not dd1(s[i], s[j]) * s[i] * s[i] / (s[i] + s[j]) > 0:
                    return f"a principal shear-wave c^2 <= 0 at the uniaxial state of l = {l:.3f}"
    return None


def s25_g_pa(child: dict) -> float:
    """The G written to phaseClotProperties: 0.5*E1 under LT (ONE float), else the child's G_pa untouched."""
    return 0.5 * s25_lt_coeffs(child)["E1"] if s25_is_lt(child) else child["G_pa"]


def s25_network_pressure_coeff(child: dict) -> float:
    """The networkPressureCoeff written: kappa under LT (ONE float), else the child's value (default 1.0)."""
    return s25_lt_coeffs(child)["kappa"] if s25_is_lt(child) else float(child.get("network_pressure_coeff", 1.0))


def s25_skeleton_law_refusal(child: dict, spec: dict) -> None:
    """S25 section 5 / solver-engineer 07 on the CONTROLS entry, for EVERY child. Mirrors the solver's config refusals so a
    child carrying one fails here and not after a VM boot, plus the three the solver cannot see (an inert coeffs block under the
    shipped law; the keys on a library that never reads them; a second, disagreeing copy of G or networkPressureCoeff)."""
    cid = child["child_id"]
    named = [k for k in S25_LT_CHILD_KEYS if k in child]
    if "skeleton_law" in child:
        _l = child["skeleton_law"]
        if not isinstance(_l, str) or _l not in S25_SKELETON_LAWS:
            raise ValueError(f"{cid}: skeleton_law {_l!r} is not one of {', '.join(S25_SKELETON_LAWS)} (S25 section 5).")
    lt = s25_is_lt(child)
    if named and child.get("solver_library") in S25_LT_UNREAD_LIBRARIES:
        raise ValueError(
            f"{cid}: {', '.join(named)} on solver_library {child['solver_library']}: that library predates S25 build 2 and "
            f"never reads them, so the key would be silently inert (S25 section 5).")
    if "skeleton_law_coeffs" in child and not lt:
        raise ValueError(
            f"{cid}: skeleton_law_coeffs is read only under skeleton_law {S25_LT} or {S25_FN}; under the shipped law the solver does not "
            f"read skeletonLawCoeffs, so the block would be silently inert (S25 section 5).")
    if "elastic_courant_modulus" in child:
        _m = child["elastic_courant_modulus"]
        if not isinstance(_m, str) or _m not in S25_COURANT_MODULI:
            raise ValueError(f"{cid}: elastic_courant_modulus {_m!r} is not one of {', '.join(S25_COURANT_MODULI)} "
                             f"(S25 section 3A).")
        if _m == "tangent" and not lt:
            raise ValueError(
                f"{cid}: elastic_courant_modulus tangent is refused under the shipped law: the shipped wave CFL reads G0 and "
                f"moving it would break F1 (S25 section 5). Use constant, or skeleton_law {S25_LT} or {S25_FN}.")
    if not lt:
        return
    if spec.get("core_shell"):
        raise ValueError(
            f"{cid}: skeleton_law {child['skeleton_law']} with coreShell is refused: GField is a geometric blend of Gcore and G there, which "
            f"one E1 cannot match (S25 sections 2A, 5; red team 04 change 10). Series {child['series']!r} has core_shell true.")
    if "skeleton_law_coeffs" not in child:
        raise ValueError(f"{cid}: skeleton_law {child['skeleton_law']} needs skeleton_law_coeffs {{E1_pa E2_pa D1 D2 kappa}}; it is missing "
                         f"(S25 section 5: no default for any of them).")
    c = child["skeleton_law_coeffs"]
    want = [ck for ck, _dk in S25_LT_COEFFS]
    tens = [ck for ck, _dk in S42_LT_TENSION]
    if not isinstance(c, dict) or sorted(c) not in (sorted(want), sorted(want + tens)):
        raise ValueError(
            f"{cid}: skeleton_law_coeffs must hold exactly {', '.join(want)}, or those and all three of {', '.join(tens)} "
            f"(S42 section 9 item 1); got {sorted(c) if isinstance(c, dict) else type(c).__name__} (a missing key is refused; "
            f"an extra key would be silently inert).")
    want = [ck for ck, _dk in s25_lt_pairs(c)]
    for ck in want:
        v = c[ck]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
            raise ValueError(f"{cid}: skeleton_law_coeffs {ck} {v!r} is not a finite number (S25 section 5).")
    k = s25_lt_coeffs(child)
    if not (k["E1"] > 0 and k["E2"] > 0):
        raise ValueError(f"{cid}: skeleton_law_coeffs E1_pa {k['E1']!r}, E2_pa {k['E2']!r}: both moduli must be > 0 (S25 section 5).")
    if not k["D1"] < k["D2"]:
        raise ValueError(f"{cid}: skeleton_law_coeffs D1 {k['D1']!r} >= D2 {k['D2']!r}: D1 < D2 is required (S25 section 5).")
    if not k["D1"] >= 0:
        raise ValueError(f"{cid}: skeleton_law_coeffs D1 {k['D1']!r} < 0: the breaks 1 -+ D1 would invert and the tau table be "
                         f"undefined (S25 section 5; the solver refuses it too).")
    if not k["kappa"] > 0:
        raise ValueError(f"{cid}: skeleton_law_coeffs kappa {k['kappa']!r} must be > 0: K0 = kappa*E1/2 is the bulk modulus of "
                         f"the pole law, and kappa <= 0 removes or inverts it (generator-side; the solver only needs it finite).")
    if "D2t" in k:
        if not (k["E2t"] > 0 and 0 < k["D1t"] < k["D2t"]):
            raise ValueError(f"{cid}: skeleton_law_coeffs E2t_pa {k['E2t']!r}, D1t {k['D1t']!r}, D2t {k['D2t']!r}: the tension branch needs "
                             f"E2t_pa > 0 and 0 < D1t < D2t (S42 section 9 item 2; the solver refuses it too).")
        bad = s42_lt_admissibility(k)
        if bad:
            raise ValueError(f"{cid}: skeleton_law_coeffs E2t_pa {k['E2t']!r}, D1t {k['D1t']!r}, D2t {k['D2t']!r}: the law is not admissible: "
                             f"{bad} (S42 section 9 item 3; the solver refuses it too).")
    phi0 = child.get("skeleton_volume_fraction", 0.01)
    if isinstance(phi0, bool) or not isinstance(phi0, (int, float)) or not math.isfinite(phi0) or not phi0 < 1:
        raise ValueError(f"{cid}: skeleton_volume_fraction {phi0!r} must be < 1 under {child['skeleton_law']}: the network pole is 1 there and "
                         f"phi0 >= 1 is refused (S25 section 5).")
    for key, derived, what in (("G_pa", s25_g_pa(child), "0.5*E1_pa"),
                               ("network_pressure_coeff", s25_network_pressure_coeff(child), "kappa")):
        if key in child and child[key] != derived:
            raise ValueError(
                f"{cid}: {key} {child[key]!r} disagrees with {what} = {derived!r}: under {child['skeleton_law']} the value is derived from ONE "
                f"float and the solver refuses any other (S25 sections 2A, 5). Omit {key}, or state exactly {derived!r}.")


def s25_pairs_refusal(controls: dict) -> None:
    """S25 section 12.1 on the CONTROLS file: the assessor marks a paired comparison VOID when its arms ran on different CPUs
    (assess_case.py s25_pair_status); it reads the pairs from the top-level `s25_paired_comparisons`, a list of
    {pair_id, arms}. Absent = no pairs. Refused here, before a run, so a typo cannot reach the assessment: a non-list, an entry
    that is not exactly {pair_id, arms}, a repeated pair_id, fewer than two arms, a repeated arm, an arm that is not a child."""
    if "s25_paired_comparisons" not in controls:
        return
    pairs = controls["s25_paired_comparisons"]
    ids = {c["child_id"] for c in controls["children"]}
    if not isinstance(pairs, list):
        raise ValueError("s25_paired_comparisons must be a list of {pair_id, arms} (S25 section 12.1).")
    seen = set()
    for i, e in enumerate(pairs):
        if not isinstance(e, dict) or sorted(e) != ["arms", "pair_id"]:
            raise ValueError(f"s25_paired_comparisons[{i}] must hold exactly pair_id and arms (S25 section 12.1); "
                             f"an extra key would be silently inert.")
        if not isinstance(e["pair_id"], str) or not e["pair_id"] or e["pair_id"] in seen:
            raise ValueError(f"s25_paired_comparisons[{i}] pair_id {e['pair_id']!r} must be a non-empty string, unique "
                             f"(S25 section 12.1).")
        seen.add(e["pair_id"])
        arms = e["arms"]
        if not isinstance(arms, list) or len(arms) < 2 or len(set(map(str, arms))) != len(arms):
            raise ValueError(f"s25_paired_comparisons[{i}] ({e['pair_id']}) arms {arms!r} must be a list of at least two "
                             f"distinct child_ids (S25 section 12.1).")
        unknown = [a for a in arms if a not in ids]
        if unknown:
            raise ValueError(f"s25_paired_comparisons[{i}] ({e['pair_id']}) names {unknown}, which are not child_ids in "
                             f"mainCaseControls.json (S25 section 12.1).")


# S26 (research/designs/2026-10-17-S26-remove-redundant-elastic-dt-bounds.md rev. 2 + rev. 2.1 D7): the be accuracy
# bound's declared per-step tolerance on the be stress shape, as a per-child OPTION. Child key (optional; ABSENT means the
# solver's default 1e-2 and nothing is written, so every earlier dictionary is byte-identical):
#   be_accuracy_epsilon   float in (0, 5e-2]   -> phaseClotProperties beAccuracyEpsilon
# 5e-2 is the largest value priced (physics 06 row 11); the solver refuses the same range. It is a declared tolerance, not a
# switch: no value turns the bound off. Refused on a library that predates S26 (it would be silently inert there).
S26_EPS_KEY = "be_accuracy_epsilon"
S26_EPS_MAX = 5e-2
S26_UNREAD_LIBRARIES = ("s22", "p2prime", "baseline")


def s26_epsilon_refusal(child: dict) -> None:
    """S26 D7 on the CONTROLS entry: the solver's range refusal, plus the one it cannot see (the key on a library that never
    reads it)."""
    if S26_EPS_KEY not in child:
        return
    cid = child["child_id"]
    v = child[S26_EPS_KEY]
    if child.get("solver_library") in S26_UNREAD_LIBRARIES:
        raise ValueError(
            f"{cid}: {S26_EPS_KEY} on solver_library {child['solver_library']}: that library predates S26 and never reads "
            f"beAccuracyEpsilon, so the key would be silently inert (S26 rev. 2.1 D7).")
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(float(v)) \
            or not (0.0 < float(v) <= S26_EPS_MAX):
        raise ValueError(
            f"{cid}: {S26_EPS_KEY} {v!r} must be a number in (0, {S26_EPS_MAX!r}]: it is the declared per-step tolerance on "
            f"the be stress shape and {S26_EPS_MAX!r} is the largest value priced (S26 rev. 2.1 D7; physics 06).")


def s26_write_epsilon(props: Path, child: dict) -> None:
    """Write beAccuracyEpsilon ONLY for a child that names be_accuracy_epsilon (every other dictionary is byte-identical)."""
    if S26_EPS_KEY in child:
        add_or_replace_entry(props, "beAccuracyEpsilon", repr(float(child[S26_EPS_KEY])))


def s26_epsilon_readback(props: Path, child: dict) -> None:
    """On the WRITTEN dictionary: beAccuracyEpsilon appears exactly once, to the last bit, when the child names it, and not at
    all otherwise."""
    text = re.sub(r"//[^\n]*", "", props.read_text())
    got = re.findall(r"(?m)^\s*beAccuracyEpsilon\s+([^;\s]+)\s*;", text)
    want = [float(child[S26_EPS_KEY])] if S26_EPS_KEY in child else []
    if [float(g) for g in got] != want:
        raise ValueError(f"{child['child_id']}: beAccuracyEpsilon written as {got!r}, expected {want!r} (S26 rev. 2.1 D7).")


# S26 (CE ruling 2026-10-17 on solver-engineer 08 point 5; docket 20261017-0525 DECISIONS): the S26 solver prices the
# elastic stability bound ONLY in the blockCoupled step and no longer bounds dt by dtWave/dtKV, so it REFUSES every other
# momentumPressureCoupling (a FatalError, .C "is refused under S26"). The same refusal here, for every child on the live
# library (no solver_library key); an ABSENT key is the solver's default, segregated, and is refused too. A child pinned to
# a library that predates S26 (S26_UNREAD_LIBRARIES) keeps dtWave and may stay segregated. Run AFTER every other per-child
# refusal, so each earlier refusal still fires for its own reason first.
def s26_coupling_refusal(child: dict) -> None:
    if child.get("solver_library") in S26_UNREAD_LIBRARIES:
        return
    mpc = child.get("momentum_pressure_coupling", "segregated")
    if mpc != "blockCoupled":
        raise ValueError(
            f"{child['child_id']}: momentum_pressure_coupling {mpc!r}{' (absent: the default)' if 'momentum_pressure_coupling' not in child else ''} "
            f"on the live library: the S26 solver refuses it (FatalError), because the elastic stability bound is computed only "
            f"in the blockCoupled step and dtWave and dtKV no longer bound dt, so the segregated path would have no elastic "
            f"stability bound. Name momentum_pressure_coupling blockCoupled, or pin solver_library s22 (S26 CE ruling 2026-10-17).")


# S26 THE COLAB-ONLY CHECKS (CE ruling 2026-10-17 point 3; design section 5 A.2 (ii) and A.3; solver-engineer 08b). Two
# short launch-1 children of BATCH 84 that need the built binary, scored by scripts/s26_do_nothing_check.py:
#   s26_colab_check "do_nothing"      a Y FLOW-GATE child (B79's dictionaries, no clot) stopped after S26_DN_STEPS steps by
#                                     the RT-1 step-count stop (stop_after_step, scripts/step_stop_watcher.py) WITHOUT
#                                     write_every_step (one writeNow at the stop, not a full write per step); end_time_s is
#                                     only the backstop and must not end the run before that step; wall_budget_h <= 0.5 h.
#   s26_colab_check "restart_inject"  an RT-1 B child (restart_from_child, restart_index, write_every_step, stop_after_step)
#                                     whose restart directory's uniform/phaseClotState gets s26ElasticRate = F / deltaT_N0
#                                     (s26_inject_rate_factor F > 1; restart_driver.py writes it, 17 digits, and records it
#                                     in restart.json) before foamRun: the nearest live test of a persisted rate > 0, since
#                                     no dictionary produces r > 4 (every returned run has r_max 0.75-1.30). It is NOT a
#                                     bit-exact restart of its sibling by construction, so it is never in s25_rt1_pairs.
# Both run on the live library only (they test the S26 build). Each key is refused wherever nothing would read it.
S26_CHECK_KEY = "s26_colab_check"
S26_CHECKS = ("do_nothing", "restart_inject")
S26_INJECT_KEY = "s26_inject_rate_factor"
S26_DN_STEPS = 15                  # design section 5 A.2 (ii): "a B79 15-step dry run"


def s26_colab_check_refusal(child: dict, series: dict, by_id: dict) -> None:
    named = [k for k in (S26_CHECK_KEY, S26_INJECT_KEY) if k in child]
    if not named:
        return
    cid = child["child_id"]
    check = child.get(S26_CHECK_KEY)
    if check not in S26_CHECKS:
        raise ValueError(f"{cid}: {S26_CHECK_KEY} {check!r} must be one of {', '.join(S26_CHECKS)} "
                         f"({', '.join(named)} would otherwise be silently inert; S26 CE ruling 2026-10-17 point 3).")
    if "solver_library" in child:
        raise ValueError(f"{cid}: {S26_CHECK_KEY} tests the S26 build, so it runs on the live library; on solver_library "
                         f"{child['solver_library']} it would test another binary.")
    if check == "do_nothing":
        if S26_INJECT_KEY in child:
            raise ValueError(f"{cid}: {S26_INJECT_KEY} is read only with {S26_CHECK_KEY} restart_inject; here it would be silently inert.")
        if y_series_kind(series.get("y_gate")) != "gate":
            raise ValueError(f"{cid}: {S26_CHECK_KEY} do_nothing is the B79 dry run (design section 5 A.2 (ii)): a Y flow-gate series "
                             f"child, no clot; series {child['series']!r} is not one.")
        for k in ("write_every_step", "restart_from_child", "restart_index", "frame_interval_s", "frame_fields"):
            if k in child:
                raise ValueError(f"{cid}: {k} is not read by the S26 do-nothing child (it stops after {S26_DN_STEPS} steps with one "
                                 f"writeNow); here it would be silently inert or would write every step.")
        if child.get("stop_after_step") != S26_DN_STEPS or not _plain_int(child.get("stop_after_step")):
            raise ValueError(f"{cid}: stop_after_step {child.get('stop_after_step')!r} must be {S26_DN_STEPS} (design section 5 A.2 (ii): a "
                             f"{S26_DN_STEPS}-step dry run; scripts/s26_do_nothing_check.py b79 reads steps 1-{S26_DN_STEPS}).")
        et, dtm = child.get("end_time_s"), float(child.get("max_delta_t_s", series["max_delta_t_s"]))
        if isinstance(et, bool) or not isinstance(et, (int, float)) or not (S26_DN_STEPS * dtm <= float(et) < float(series["end_time_s"])):
            raise ValueError(f"{cid}: end_time_s {et!r} is the do-nothing child's backstop: it must lie in [{S26_DN_STEPS} max_delta_t_s = "
                             f"{S26_DN_STEPS * dtm:.3e}, {series['end_time_s']}) s, so that it can never end the run before step {S26_DN_STEPS}.")
        wh = child.get("wall_budget_h")
        if isinstance(wh, bool) or not isinstance(wh, (int, float)) or not 0 < wh <= S25_RT1_WALL_BUDGET_MAX_H:
            raise ValueError(f"{cid}: the do-nothing child needs wall_budget_h in (0, {S25_RT1_WALL_BUDGET_MAX_H}] h (the backstop of a "
                             f"{S26_DN_STEPS}-step run); got {wh!r}.")
        return
    # restart_inject
    if "restart_from_child" not in child or "write_every_step" not in child:
        raise ValueError(f"{cid}: {S26_CHECK_KEY} restart_inject is an RT-1 B child (restart_from_child, restart_index, write_every_step, "
                         f"stop_after_step): restart_driver.py injects the rate into the directory it restarts from; without them "
                         f"the key would be silently inert.")
    f = child.get(S26_INJECT_KEY)
    if isinstance(f, bool) or not isinstance(f, (int, float)) or not math.isfinite(float(f)) or not float(f) > 1.0:
        raise ValueError(f"{cid}: {S26_INJECT_KEY} {f!r} must be a number > 1: the injected rate is F / deltaT_N0, so dt <= 1/rate = "
                         f"deltaT_N0 / F binds the first restarted step only when F > 1 (otherwise the test would be silently inert).")
    a = by_id.get(child["restart_from_child"])
    if a is not None and S26_CHECK_KEY in a:
        raise ValueError(f"{cid}: its source {child['restart_from_child']} is itself an S26 check child; the injection restarts from a "
                         f"plain RT-1 A.")


def s26_check_json(spec: dict, child: dict) -> None:
    """child.json: what restart_driver.py, assess_case.py and scripts/s26_do_nothing_check.py read (only a child that names them)."""
    for k in (S26_CHECK_KEY, S26_INJECT_KEY):
        if k in child:
            spec[k] = child[k]


def s25_write_skeleton_law(props: Path, child: dict) -> None:
    """Write skeletonLaw / skeletonLawCoeffs / elasticCourantModulus, ONLY for a child that names one of the three keys
    (every other dictionary is byte-identical). G and networkPressureCoeff are written elsewhere from s25_g_pa and
    s25_network_pressure_coeff."""
    if not any(k in child for k in S25_LT_CHILD_KEYS):
        return
    if "skeleton_law" in child:
        add_or_replace_entry(props, "skeletonLaw", child["skeleton_law"])
    if s25_is_lt(child):
        k = s25_lt_coeffs(child)
        body = "".join(f"    {dk} {k[dk]!r};\n" for _ck, dk in s25_lt_pairs(child["skeleton_law_coeffs"]))
        text = props.read_text()
        props.write_text(text.rstrip("\n") + "\n\nskeletonLawCoeffs\n{\n" + body + "}\n")
    if s25_is_lt(child) or "elastic_courant_modulus" in child:
        add_or_replace_entry(props, "elasticCourantModulus", child.get("elastic_courant_modulus", "tangent"))


def s25_skeleton_law_readback(props: Path, child: dict) -> None:
    """On the WRITTEN dictionary (read back, not from the expressions that wrote it): the law keys appear exactly as the
    child names them and no more, and under LT G == 0.5*E1 and networkPressureCoeff == kappa to the last bit."""
    cid = child["child_id"]
    text = re.sub(r"//[^\n]*", "", props.read_text())

    def entries(key: str) -> list:
        return re.findall(rf"(?m)^\s*{key}\s+([^;{{}}\s]+)\s*;", text)
    blocks = re.findall(r"(?m)^\s*skeletonLawCoeffs\s*\{([^}]*)\}", text)
    lt = s25_is_lt(child)
    want_law = [child["skeleton_law"]] if "skeleton_law" in child else []
    if entries("skeletonLaw") != want_law:
        raise ValueError(f"{cid}: skeletonLaw written as {entries('skeletonLaw')!r}, the child names {want_law!r} "
                         f"(S25 section 5).")
    want_m = ([child.get("elastic_courant_modulus", "tangent")]
              if (lt or "elastic_courant_modulus" in child) else [])
    if entries("elasticCourantModulus") != want_m:
        raise ValueError(f"{cid}: elasticCourantModulus written as {entries('elasticCourantModulus')!r}, expected {want_m!r} "
                         f"(S25 section 3A).")
    if len(blocks) != (1 if lt else 0) or len(re.findall(r"(?m)^\s*skeletonLawCoeffs\b", text)) != (1 if lt else 0):
        raise ValueError(f"{cid}: skeletonLawCoeffs is written {len(blocks)} times; expected {1 if lt else 0} "
                         f"(an inert block under the shipped law is refused; S25 section 5).")
    if not lt:
        return
    got = {}
    for k, v in re.findall(r"(?m)^\s*(\w+)\s+([^;\s]+)\s*;", blocks[0]):
        got[k] = v
    k = s25_lt_coeffs(child)
    for dk in k:
        if dk not in got or float(got[dk]) != k[dk]:
            raise ValueError(f"{cid}: skeletonLawCoeffs {dk} written as {got.get(dk)!r}, the child has {k[dk]!r} (S25 section 5).")
    if sorted(got) != sorted(k):
        raise ValueError(f"{cid}: skeletonLawCoeffs holds {sorted(got)!r}, not exactly {' '.join(k)}.")
    for key, value, what in (("G", 0.5 * k["E1"], "E1/2"), ("networkPressureCoeff", k["kappa"], "kappa")):
        w = entries(key)
        if len(w) != 1 or float(w[0]) != value:
            raise ValueError(f"{cid}: {key} written as {w!r}; under {child['skeleton_law']} it must be exactly {what} = {value!r}, once "
                             f"(the solver refuses any other; S25 sections 2A, 5).")


def s25_5a_refusal(child: dict, series: dict) -> None:
    """B76-5a (design rev. 2.2 section 7), on the CONTROLS entries.
    elastic_courant (-> elasticCourant, the wave-CFL coefficient; the solver's lookupOrDefault is 0.5) is read ONLY for the
    5a series, and there it is required, so the value a run used is in its own dictionary and the dt/2 child differs from
    its parent by exactly this key. The 5a series is the LT series at the S25 units: a child must name LT, and the series
    must declare its plasma (rho_kg_m3 and nu_m2_s), which the writer copies into physicalProperties as well."""
    cid = child["child_id"]
    in5a = child["series"] in S25_5A_SERIES + Y_GATE_SERIES
    if "elastic_courant" in child and not in5a:
        raise ValueError(f"{cid}: elastic_courant is read only for the series {', '.join(S25_5A_SERIES + Y_GATE_SERIES)}; in "
                         f"'{child['series']}' it would be silently inert.")
    if not in5a:
        return
    if "elastic_courant" not in child:
        raise ValueError(f"{cid}: a 5a child must state elastic_courant (0.5 tangent, 0.25 the dt/2 arm): the solver's "
                         f"default must not decide the Richardson pair.")
    x = child["elastic_courant"]
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not (math.isfinite(x) and 0.0 < x <= 1.0):
        raise ValueError(f"{cid}: elastic_courant {x!r} must be a number in (0, 1]: 0 switches the wave CFL off "
                         f"(.C L13003) and above 1 a shear wave crosses more than a cell per step.")
    if not s25_is_lt(child):
        raise ValueError(f"{cid}: series {child['series']!r} is the LT series; the child must name skeleton_law "
                         f"{S25_LT} with its coefficients (S25 section 7, B76-5a).")
    if "rho_kg_m3" not in series or "nu_m2_s" not in series:
        raise ValueError(f"{cid}: series {child['series']!r} must declare rho_kg_m3 and nu_m2_s: the writer copies the "
                         f"series' nu into constant/physicalProperties, which the momentum equation reads.")
    wi = child.get("write_interval_s", series["write_interval_s"])
    end = child.get("end_time_s", series["end_time_s"])
    if child["series"] in Y_GATE_SERIES:
        return          # the Y child writes at runTimes k x tau1 with endTime 18 tau1 + a margin; y_gate_series_refusal checks that schedule
    if not _is_multiple(end, wi):
        raise ValueError(f"{cid}: end_time_s {end} is not a whole number of write intervals ({wi}); OpenFOAM-13 would "
                         f"end the run without a full write.")


def s25_5a_write(case: Path, props: Path, child: dict, series: dict) -> None:
    """The 5a-only entry: elasticCourant in phaseClotProperties. (The plasma's nu in constant/physicalProperties is now
    written for every series that declares one, by series_plasma_write: OI-76.)"""
    if child["series"] not in S25_5A_SERIES + Y_GATE_SERIES:
        return
    add_or_replace_entry(props, "elasticCourant", repr(float(child["elastic_courant"])))


def _scalar_entry(path: Path, key: str, cid: str) -> float:
    """The one value of `key` in the WRITTEN dictionary `path` (dimensioned or bare; comments stripped)."""
    got = re.findall(rf"(?m)^\s*{key}\s+(?:\[[^\]]+\]\s+)?([^;\s]+)\s*;", re.sub(r"//[^\n]*", "", path.read_text()))
    if len(got) != 1:
        raise ValueError(f"{cid}: {path.name} holds {key} {len(got)} times, expected once.")
    return float(got[0])


def s25_5a_readback(case: Path, props: Path, child: dict, series: dict) -> None:
    """Read the 5a-only entry back from the WRITTEN file (not from the expression that wrote it)."""
    if child["series"] not in S25_5A_SERIES + Y_GATE_SERIES:
        return
    if _scalar_entry(props, "elasticCourant", child["child_id"]) != float(child["elastic_courant"]):
        raise ValueError(f"{child['child_id']}: elasticCourant written as {_scalar_entry(props, 'elasticCourant', child['child_id'])!r}, "
                         f"the child has {child['elastic_courant']!r}.")


def series_plasma_write(case: Path, series: dict) -> None:
    """OI-76 (S25 section 12.8). A series that declares nu_m2_s (the Xu series, the 5a series) runs ITS plasma: the momentum equation
    reads nu from constant/physicalProperties (the fluid module's viscosity model), while the Darcy drag reads nu and rho from
    phaseClotProperties, which the props loop above writes. Until 2026-10-10 only phaseClotProperties was written, so every Xu run
    solved momentum at the template's 3.3333e-6 while its drag used Xu's 3.902e-6 (OI-76: 14.6% low wall shear stress). A series
    that declares no nu_m2_s is not touched (its physicalProperties stays the template's bytes). rho has NO physicalProperties
    entry: the viscosity model reads nu only and the solver reads rho from phaseClotProperties (.C L687), so a rho key written
    there would be silently inert; series_plasma_readback reads the phaseClotProperties rho against the series instead."""
    if "nu_m2_s" not in series:
        return
    replace_entry(case / "constant" / "physicalProperties", "nu", repr(float(series["nu_m2_s"])))


PORE_DIMS = "[0 2 -1 0 0 0 0]"


def props_write_pore_viscosity(props: Path, series: dict, fixed: dict) -> None:
    """S33 F4 (design 2026-11-18-S33-fixes-release section 2.5, DECISIONS D4/D6). The Darcy drag's viscosity is the PORE fluid's: the solver reads a REQUIRED `nuPore`
    (dimensioned like nu; no default, so a missing key stops the run at construction) beside nu. Written from the series' recorded `nu_pore_m2_s` (material_fixed's for a series
    that declares no plasma), directly after the nu line of the template, which does not carry it (the template is the smoke case's and is shared). nu is untouched: the momentum
    equation, the shear diagnostics and the dtKV bounds read it."""
    text = props.read_text()
    updated, count = re.subn(r"(?m)^(nu\s+\[[^\]]+\]\s+[^;]+;\n)", lambda m: f"{m.group(1)}nuPore {PORE_DIMS} {float(series.get('nu_pore_m2_s', fixed['nu_pore_m2_s']))!r};\n", text, count=1)
    if count != 1 or len(re.findall(r"(?m)^\s*nuPore\s", updated)) != 1:
        raise ValueError(f"{props}: expected the template's one nu line and no nuPore before it is written")
    props.write_text(updated)


def series_plasma_readback(case: Path, props: Path, child: dict, series: dict, fixed: dict) -> None:
    """OI-76, for EVERY child: nu in physicalProperties, nu in phaseClotProperties and rho in phaseClotProperties are read back from
    the WRITTEN files and must equal the series' declared plasma (or material_fixed's where the series declares none): the two
    nu are one number, the number the series says."""
    cid = child["child_id"]
    phys = case / "constant" / "physicalProperties"
    want_nu = float(series.get("nu_m2_s", fixed["nu_m2_s"]))
    want_rho = float(series.get("rho_kg_m3", fixed["rho_kg_m3"]))
    nu_phys, nu_props = _scalar_entry(phys, "nu", cid), _scalar_entry(props, "nu", cid)
    if nu_phys != want_nu or nu_props != want_nu:
        raise ValueError(f"{cid}: nu is {nu_phys!r} in physicalProperties and {nu_props!r} in phaseClotProperties; the series says "
                         f"{want_nu!r}. The two must be one number (OI-76: the momentum equation reads physicalProperties, the "
                         f"drag reads phaseClotProperties).")
    if _scalar_entry(props, "rho", cid) != want_rho:
        raise ValueError(f"{cid}: rho is {_scalar_entry(props, 'rho', cid)!r} in phaseClotProperties; the series says {want_rho!r}.")
    # S33 F4: nuPore, the drag's viscosity. Written once in phaseClotProperties (the solver's required lookup), dimensioned like nu, equal to the series' RECORDED pore value (material_fixed's where the series
    # declares none); and absent from physicalProperties, where nothing reads it (the viscosity model reads nu only), so a key put there would be silently inert and the drag would run on a default of nobody's choosing.
    want_pore = float(series.get("nu_pore_m2_s", fixed["nu_pore_m2_s"]))
    if re.search(r"(?m)^\s*nuPore\b", re.sub(r"//[^\n]*", "", phys.read_text())):
        raise ValueError(f"{cid}: physicalProperties holds nuPore: the viscosity model reads nu only, so the key would be silently inert; the pore viscosity belongs in phaseClotProperties.")
    got_pore = _scalar_entry(props, "nuPore", cid)
    if got_pore != want_pore:
        raise ValueError(f"{cid}: nuPore is {got_pore!r} in phaseClotProperties; the series' recorded pore viscosity is {want_pore!r} (nu is {nu_props!r}: the drag's viscosity is the pore fluid's, S33 F4).")
    if not re.search(r"(?m)^nuPore \[0 2 -1 0 0 0 0\] ", props.read_text()):      # a literal, not PORE_DIMS: the read-back must not share the writer's constant
        raise ValueError(f"{cid}: nuPore is not written as a dimensioned scalar [0 2 -1 0 0 0 0] (m2/s), as the solver's lookup reads it.")


def s23_build_refusal(child: dict) -> None:
    """Design section 13.2 item 4, on the CONTROLS entry, for EVERY child."""
    cid = child["child_id"]
    lib = child.get("solver_library")
    s23_build = lib in S23_BUILD_LIBRARIES
    nv = str(child.get("network_viscosity", "none"))
    has_marker = "sensitivity_limit" in child
    if has_marker:
        _m = child["sensitivity_limit"]
        if not isinstance(_m, str) or _m not in S23_SENSITIVITY_VALUES:
            raise ValueError(
                f"{cid}: sensitivity_limit {_m!r} is not one of "
                f"{', '.join(S23_SENSITIVITY_VALUES)} (S23 section 13.2 item 4: the solver "
                f"refuses any other value).")
        if cid != S23_SENSITIVITY_CHILD:
            raise ValueError(
                f"{cid}: sensitivity_limit is allowed only on {S23_SENSITIVITY_CHILD}, the one "
                f"labelled tan delta -> 0 sensitivity arm (S23 section 13.2 item 4); on any other "
                f"child it would label an R3-off run as a sensitivity arm.")
        if nv == "kelvinVoigt":
            raise ValueError(
                f"{cid}: sensitivity_limit together with network_viscosity kelvinVoigt is refused: "
                f"the marker labels the R3-off limit only, so it cannot waive the tau_v floor "
                f"(S23 section 13.2 item 4, CE ratification of solver-engineer report 24).")
        if not s23_build:
            raise ValueError(
                f"{cid}: sensitivity_limit is read only by the S23 solver; solver_library "
                f"{lib} runs another library, so the key would be silently inert.")
    if not s23_build:
        return
    # The PHASE_CLOT_S23 populations (T, Pi, M) are the END-OF-STEP partition only while nothing
    # rewrites the partition after the step's block solve, which holds for nOuterCorrectors 1
    # (solver-engineer report 24, site list; design section 13.6 hand-off to the case engineer).
    # The default is 1 (fvSolution is rewritten per child); a child that names another is refused.
    if "n_outer_correctors" in child and child["n_outer_correctors"] != 1:
        raise ValueError(
            f"{cid}: n_outer_correctors {child['n_outer_correctors']!r} is refused on the S23 build: "
            f"the logged T, Pi and M are the end-of-step partition only with nOuterCorrectors 1 "
            f"(S23 section 13.6).")
    if nv == "none":
        if cid != S23_SENSITIVITY_CHILD:
            raise ValueError(
                f"{cid}: network_viscosity none (or absent: the default is none) is refused on the "
                f"S23 build: R3 is required (S23 section 13.2 item 4). Name network_viscosity "
                f"kelvinVoigt with tau_v_s >= {S23_TAU_V_FLOOR_S:g}, or pin solver_library s22 to "
                f"keep an earlier run's physics.")
        if not has_marker:
            raise ValueError(
                f"{cid}: network_viscosity none on the S23 build needs the explicit marker "
                f"sensitivity_limit \"tanDelta0\" (S23 section 13.2 item 4: the labelled tan delta "
                f"-> 0 sensitivity arm).")
        return
    if nv == "kelvinVoigt":
        if "tau_v_s" not in child:
            raise ValueError(
                f"{cid}: network_viscosity kelvinVoigt on the S23 build needs an explicit tau_v_s "
                f"(the solver default 2.5e-4 s is below the {S23_TAU_V_FLOOR_S:g} s floor; "
                f"S23 section 13.2 item 4).")
        # S25 section 2F: the comparison is the solver's own, on the WRITTEN value: networkViscosityTau
        # = S_t * tau_v_s against `timeScale * 5e-4`, both formed here exactly as the writer forms them.
        _s = time_scale_of(child)
        _t = child["tau_v_s"]
        if not (_s * _t >= _s * S23_TAU_V_FLOOR_S):
            raise ValueError(
                f"{cid}: tau_v_s {_t!r} is below the {S23_TAU_V_FLOOR_S:g} s floor of the S23 build "
                f"(physics-assured 5e-4 and 1.5e-3 s; S23 section 13.2 item 4). At time_scale {_s!r} the "
                f"written networkViscosityTau {_s * _t!r} is below the solver's floor "
                f"timeScale x {S23_TAU_V_FLOOR_S:g} = {_s * S23_TAU_V_FLOOR_S!r} (S25 section 2F).")


def kept_option_refusal(child: dict, core_shell: bool) -> None:
    """Refuse, for EVERY child, a value or combination of the eight options that
    stay options (S21 section 1.2) which the solver refuses. The 78 built-in
    options have no refusal here: builtin_control_refusal() refuses the key.
    Each guard below is the shipped one with the built-in values substituted
    (contentModel true, networkPressureModel convexExcess, networkPressureReference
    deposited, eulerianSolid true, releasedCarrier material, elasticCoupling
    implicitTangent, faceConsistentElasticForce false, networkRupture fibreRelease)."""
    cid = child["child_id"]
    for _key, _dict_key, _allowed in (*S13_SWITCHES, *S15_SWITCHES, *S18P_SWITCHES,
                                      *S19_SWITCHES):
        if _key in child and str(child[_key]) not in _allowed:
            raise ValueError(
                f"{cid}: {_key} {str(child[_key])!r} is not one of "
                f"{', '.join(_allowed)}."
            )
    _npw = child.get("network_pressure_weight")
    if _npw in ("networkPresence", "contentRatio") and not float(
            child.get("residual_chi", 0.0)) > 0:
        raise ValueError(
            f"{cid}: network_pressure_weight {_npw} ramps to zero below "
            f"residual_chi of deposited network, which keeps the lumen free of "
            f"network pressure; residual_chi must be positive."
        )
    if child.get("material_label_basis") == "contentComposition" and not core_shell:
        raise ValueError(
            f"{cid}: material_label_basis contentComposition derives the "
            f"core/shell label from the core and shell contents; it needs a "
            f"core_shell series."
        )
    if "tau_v_s" in child:
        _t = child["tau_v_s"]
        if isinstance(_t, bool) or not isinstance(_t, (int, float)) or not _t > 0:
            raise ValueError(
                f"{cid}: tau_v_s {_t!r} must be a positive number of seconds "
                f"(eta_n = G tau_v/phi0; S19 section 12)."
            )
    block = str(child.get("momentum_pressure_coupling", "segregated")) == "blockCoupled"
    r3 = str(child.get("network_viscosity", "none")) == "kelvinVoigt"
    if r3 and not block:
        raise ValueError(
            f"{cid}: network_viscosity kelvinVoigt needs "
            f"momentum_pressure_coupling blockCoupled: R3 is unstable at the "
            f"design dt in every segregated placement (OI-44; S19 section 12)."
        )
    if r3 and _npw == "contentRatio":
        raise ValueError(
            f"{cid}: network_viscosity kelvinVoigt with "
            f"network_pressure_weight contentRatio is refused: C stays off "
            f"(S19 section 12)."
        )
    if block and _npw == "contentRatio":
        raise ValueError(
            f"{cid}: momentum_pressure_coupling blockCoupled with "
            f"network_pressure_weight contentRatio is refused (S19 section 2; "
            f"C off)."
        )
    if "tau_v_s" in child and not r3:
        raise ValueError(
            f"{cid}: tau_v_s is read only under network_viscosity "
            f"kelvinVoigt; without it the key would be silently inert (S19 "
            f"section 12)."
        )


# Keys the retired children used and no kept child sets; their read sites are deleted.
RETIRED_CONTROL_KEYS = frozenset({
    "linear_schemes", "platelet_solver_tolerance", "platelet_solver_maxiter",
    "s17_discriminator", "unlocalised_deposition_accepted", "clot_in_throat",
})


def dictionary_key_refusal(props: Path) -> None:
    """The written phaseClotProperties may carry no built-in option and no deleted
    parameter, whatever put it there (template, a switch table, a child override):
    the solver refuses each by name at construction (s21BuiltInKeys, s21DeletedKeys),
    so a child carrying one would abort on Colab. Statements only; comments are not
    entries."""
    text = re.sub(r"//[^\n]*", "", props.read_text())
    text = re.sub(r"(?s)/\*.*?\*/", "", text)
    text = re.sub(r"(?s)FoamFile\s*\{.*?\}", "", text, count=1)
    keys = re.findall(r"(?m)^\s*([A-Za-z]\w*)\s", text)
    built = sorted(set(keys) & set(BUILT_IN))
    dead = sorted(set(keys) & DELETED_KEYS)
    if built or dead:
        raise ValueError(
            f"{props}: the dictionary carries "
            + (f"built-in option(s) {built} (S21 section 1.2) " if built else "")
            + (f"deleted parameter(s) {dead} (s21DeletedKeys) " if dead else "")
            + "which the solver refuses by name at construction; remove them from the "
            "template or the writer.")


def builtin_control_refusal(controls: dict) -> None:
    """A control key naming a built-in option is refused: it would be silently
    inert (S21 section 1.2 and 3; pattern 7). The solver refuses the same keys
    in a dictionary."""
    camel = set(BUILT_IN)
    snake = {re.sub(r"(?<=[a-z0-9])([A-Z])", lambda m: "_" + m.group(1).lower(), k).lower()
             for k in camel}
    deleted_snake = {re.sub(r"(?<=[a-z0-9])([A-Z])", lambda m: "_" + m.group(1).lower(), k).lower(): k
                     for k in DELETED_KEYS}
    where = [("child " + c["child_id"], c) for c in controls["children"]]
    where += [("series " + n, s) for n, s in controls["series"].items()]
    where += [(n, controls[n]) for n in ("coupling", "material_fixed", "growth_parameters")]
    for label, block in where:
        for key in block:
            if key in RETIRED_CONTROL_KEYS:
                raise ValueError(
                    f"{label}: {key!r} was read only by a branch S21 deleted with the "
                    f"retired children; it would be silently inert (S21 section 3).")
            if key in DELETED_KEYS or key in deleted_snake or key in DELETED_CONTROL_KEYS:
                name = (key if key in DELETED_KEYS else DELETED_CONTROL_KEYS.get(key)
                        or deleted_snake[key])
                raise ValueError(
                    f"{label}: {key!r} names the deleted parameter {name}: S21 deleted its "
                    f"last read and the solver refuses it by name (s21DeletedKeys); "
                    f"remove the key (docket 20261005-1621 report 10).")
            if key in camel or key in snake:
                name = key if key in camel else next(
                    k for k in camel
                    if re.sub(r"(?<=[a-z0-9])([A-Z])", lambda m: "_" + m.group(1).lower(), k).lower() == key)
                raise ValueError(
                    f"{label}: {key!r} names the built-in option {name}, which the "
                    f"solver runs at {BUILT_IN[name]!r} and no longer reads; "
                    f"remove the key (S21 section 1.2)."
                )




# XU ET AL. 2017, FIGURE 5 (2026-09-30): research/designs/2026-09-29-case-
# xu2017-fig5.md, rev. 4, APPROVED by Alireza 2026-09-30 (docket research/
# investigations/20260929-1430-case-xu2017-partially-obstructive-clot/).
# Route A: a new series of this case on the soft S18. NOT a source-33 family
# member: that family refuses growth off, and Xu's clot is predefined and does
# not grow. It gets its own refusal instead, carrying every source-33 check
# that applies plus the ones this case adds.
XU_SERIES = ("xu2017_fig5",)
# Each Xu child is em76_G4_s18 (batch 60) except in these keys, checked on the
# CONTROLS entries at generation (as S18's parent rule), so a copy that drifts
# in a solver switch is refused rather than launched. Design section 1.
XU_PARENT = "em76_G4_s18"
XU_PARENT_DIFFERS_IN = {
    "series", "child_id", "expectation", "_every_number_and_its_source",
    "_what_a_failing_run_looks_like", "_why_this_child",
    # the material (DECISIONS 2026-09-29: the Xu-equivalent moduli; physics
    # 03 K3 permeability)
    "G_pa", "G_core_pa", "k0p_m2", "homogeneous_stiffness_endpoint",
    # the flow: one variable, the shear rate, with its declared velocity
    "wall_shear_rate_1_s", "mean_velocity_m_s",
    # the unbreakable bond and no core exemption (DECISIONS 2026-09-29)
    "adhesive_strength_pa", "release_core_exempt",
    # growth off and no platelet inflow (design section 1; red team 05 #3)
    "growth_rate_multiplier", "platelet_transport_only",
    "platelet_inlet_density_m3",
    # the 10 ms first leg (DECISIONS 2026-09-29)
    "end_time_s", "write_interval_s", "wall_budget_h",
}
# The four children differ from each other ONLY in the shear rate (and in the
# prose that names it: the expectation's header and the per-rate failing
# values are the same design section 4, addressed to the child).
XU_SIBLINGS_DIFFER_IN = {"child_id", "wall_shear_rate_1_s",
                         "mean_velocity_m_s", "_every_number_and_its_source",
                         "_why_this_child", "expectation",
                         "_what_a_failing_run_looks_like"}


def release_core_exempt_refusal(child: dict, series: dict) -> None:
    """releaseCoreExempt (solver default true, .C L724-726) is read in two
    places: updateReleasedIndicator() (L11252, returns at L11142 when
    advectReleased is off) and the erosion gate (L8772); both AND it with
    coreShell. Named on a child that has no core, or whose series does not
    advect released material, it would be silently inert -- refused."""
    if "release_core_exempt" not in child:
        return
    cid = child["child_id"]
    if not isinstance(child["release_core_exempt"], bool):
        raise ValueError(
            f"{cid}: release_core_exempt {child['release_core_exempt']!r} must "
            f"be true or false.")
    if not series.get("core_shell"):
        raise ValueError(
            f"{cid}: release_core_exempt is ANDed with coreShell in both of its "
            f"readers (.C L8772, L11252); this series has no core, so it would "
            f"be silently inert.")


def series_plasma_refusal(name: str, series: dict) -> None:
    """Series-level plasma (red team 05 #1): rho_kg_m3 and nu_m2_s together,
    positive and finite, or neither (then material_fixed, byte for byte)."""
    keys = [k for k in ("rho_kg_m3", "nu_m2_s", "nu_pore_m2_s") if k in series]
    if not keys:
        return
    if len(keys) != 3:
        raise ValueError(
            f"series {name}: declares {keys[0]} without its pair; a plasma is "
            f"a density AND a kinematic viscosity AND the viscosity of its pore fluid (nu_pore_m2_s, S33 F4), and part of one would run "
            f"the rest at the main case's value.")
    for k in keys:
        v = series[k]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not (
                v > 0 and math.isfinite(v)):
            raise ValueError(f"series {name}: {k} {v!r} must be a positive number.")
    # S33 F4 scope (design section 2.5): only the Y series (the ones with a y_mm block, whose pore viscosity y_mm_series_refusal compares with the derivation) take a pore fluid that is not their nu;
    # every other series keeps its drag, so its RECORDED pore value is its nu.
    if "y_mm" not in series and series["nu_pore_m2_s"] != series["nu_m2_s"]:
        raise ValueError(f"series {name}: nu_pore_m2_s {series['nu_pore_m2_s']!r} differs from nu_m2_s {series['nu_m2_s']!r}; only a Y series (with a y_mm block) has a pore viscosity of its own, every other series keeps its drag "
                         f"(S33 design section 2.5: its recorded value is its nu).")


def fixed_pore_refusal(fixed: dict) -> None:
    """material_fixed's pore viscosity (the series that declare no plasma): present, positive and finite, and its RECORDED value, the fixed nu (those series keep their drag, S33 design section 2.5)."""
    v = fixed.get("nu_pore_m2_s")
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not (v > 0 and math.isfinite(v)):
        raise ValueError(f"material_fixed: nu_pore_m2_s {v!r} must be a positive number (the solver's nuPore has no default).")
    if v != fixed["nu_m2_s"]:
        raise ValueError(f"material_fixed: nu_pore_m2_s {v!r} differs from nu_m2_s {fixed['nu_m2_s']!r}; the series that declare no plasma keep their drag (S33 design section 2.5).")


def xu_series_refusal(child: dict, series: dict, cohesive_bound: float) -> None:
    """Every way the Xu Figure 5 case can be mis-wired and still run. Design
    sections 1-3; DECISIONS 2026-09-29 and 2026-09-30; red team 05."""
    cid = child["child_id"]
    # THE SILENT TRAP (numerics 02 Q4): a pressure-driven series runs every
    # child at one inlet pressure whatever its shear rate. Declared FALSE,
    # never inherited or omitted.
    if series.get("pressure_driven") is not False:
        raise ValueError(
            f"{cid}: the Xu series must declare pressure_driven false. Xu's "
            f"inlet is a velocity (ESM A.19), and a pressure-driven series "
            f"would run all four children at one inlet pressure whatever their "
            f"shear rate (numerics 02 Q4).")
    if "inlet_pressure_m2_s2" in series or "inlet_pressure_m2_s2" in child:
        raise ValueError(
            f"{cid}: inlet_pressure_m2_s2 is read only by a pressure-driven "
            f"inlet; under the velocity inlet it would be silently inert.")
    if not series.get("flow_axis"):
        raise ValueError(
            f"{cid}: the Xu series must declare its own flow_axis (the global "
            f"one tabulates U for a 60 um channel).")
    if series.get("wall_condition") != "clotWallAdhesion":
        raise ValueError(
            f"{cid}: must use clotWallAdhesion; a fixedValue patch emits no "
            f"PHASE_CLOT_DEBOND, so A7 (debondedFaces = 0) could not be read.")
    if child["adhesive_strength_pa"] != series["unbreakable_strength_pa"]:
        raise ValueError(
            f"{cid}: the bond must be unbreakable at "
            f"{series['unbreakable_strength_pa']} Pa (DECISIONS 2026-09-29).")
    if child["adhesive_strength_pa"] <= cohesive_bound:
        raise ValueError(
            f"{cid}: 'unbreakable' must exceed the cohesive bound "
            f"{cohesive_bound} Pa.")
    if not series.get("core_shell"):
        raise ValueError(f"{cid}: the Xu clot has a core; core_shell must be true.")
    for key in ("G_core_pa", "k0p_core_m2"):
        if child.get(key) is None:
            raise ValueError(f"{cid}: must declare {key}.")
    if not child["G_core_pa"] > child["G_pa"]:
        raise ValueError(f"{cid}: the core must be stiffer than the shell.")
    if not child["k0p_m2"] > child["k0p_core_m2"]:
        raise ValueError(f"{cid}: the shell must be more permeable than the core.")
    if child.get("homogeneous_stiffness_endpoint"):
        raise ValueError(
            f"{cid}: homogeneous_stiffness_endpoint is meaningful only with "
            f"G_core_pa == G_pa; here it would be silently inert.")
    if child.get("Gc_j_m2") is not None or child.get("Gc_core_j_m2"):
        raise ValueError(f"{cid}: must not declare a toughness (Xu has none).")
    if series.get("growth") is not False:
        raise ValueError(
            f"{cid}: growth must be declared false; Xu's clot is predefined "
            f"and does not grow.")
    if child.get("platelet_transport_only") is not True:
        raise ValueError(
            f"{cid}: platelet_transport_only must be true: with growth off the "
            f"transfer driver still binds platelets unless the kinetics are off "
            f"(.C L14018), and A4 requires contentTransferRate = 0 exactly.")
    if child.get("platelet_inlet_density_m3") != 0.0:
        raise ValueError(
            f"{cid}: platelet_inlet_density_m3 must be declared 0.0: no "
            f"platelet inflow (design section 2).")
    if child.get("release_core_exempt") is not False:
        raise ValueError(
            f"{cid}: release_core_exempt must be declared false: nothing about "
            f"the core is enforced (Alireza, 2026-09-29).")
    if not (True
            and child.get("bond_hold_dilation") == 4
            and True):
        raise ValueError(
            f"{cid}: the held layer must be the solver default as em72 "
            f"(bond_hold_carrier true, bond_hold_dilation 4, bond_hold_taper "
            f"false; Alireza, 2026-09-30).")
    if "wall_budget_h" not in child:
        raise ValueError(f"{cid}: must declare wall_budget_h (the stopAtClockTime).")
    clot = series.get("clot_override", {})
    if clot.get("shape") != "halfEllipseDome":
        raise ValueError(f"{cid}: the Xu clot is the halfEllipseDome shape.")
    if clot.get("material_width_m") is None:
        raise ValueError(
            f"{cid}: material_width_m must be declared (3e-6, the model's; the "
            f"2h default is x2.09 steeper at the corner, red team 05 #1).")
    if "rho_kg_m3" not in series or "nu_m2_s" not in series:
        raise ValueError(
            f"{cid}: the Xu series must declare its plasma (rho_kg_m3, "
            f"nu_m2_s): 4 cP, not the main case's 3.5 (red team 05 #1).")


# BATCH 68 (design 2026-10-05-case-free-shell-centred-s19b, rev. 3, APPROVED
# by Alireza 2026-10-05; docket research/investigations/20261005-0010-
# run042536-b67-s19b-validation/). Each child is its batch-63 parent plus
# EXACTLY these keys (switches, then run controls), checked on the CONTROLS
# entries for every build, filtered or not. "_"-prefixed keys are commentary.
#   fsf_*: S19b blockCoupled (default eliminate) + R3 kelvinVoigt at a
#     case-specific tau_v (section 2.4) + the centred placement (section
#     2.1) + 25 ms, the 22/16 h budget and the frame output (section 3);
#   the OI-48 control pair (section 2.3): the dense parent exactly (resting),
#     to 2 ms, block and segregated; wall_budget_h 3.0 each so slot 2
#     (loose <= 16 h, then the pair) stays <= 22 h inside the dense child's;
#     frames every 0.2 ms and a full write at 2 ms (O1 fixed at the root).
FSF_RUN_KEYS = {"end_time_s", "wall_budget_h", "write_interval_s",
                "frame_interval_s", "frame_fields"}
FSF_PARENT_PAIRS = (
    # The two retired batch-63 parents (fs_G4_kxu_v250, fs_G40_klo_v250) are gone; the
    # kept free-shell children are checked against each other and against BATCH 69.
    ("fsb_G40_klo_rest", "fs_G40_klo_rest_seg", {"momentum_pressure_coupling"}, set()),
    # BATCH 69 (design 2026-10-05-case-loose-40ms-r3-pair rev. 4 section 1): the
    # batch-68 loose child at 40 ms, a 22.0 h clock budget and nothing else.
    ("fsf_G4_kxu_r3_40", "fsf_G4_kxu_v250", set(), {"end_time_s", "wall_budget_h"}),
    # solver_library: the 12 R3-off children are pinned to the S22 library (S23 section 13.2 item 5).
    ("fsf_G4_kxu_nor3_40", "fsf_G4_kxu_r3_40", {"network_viscosity", "tau_v_s", "solver_library"}, set()),
    # V21-8: the seeded q < 0 child (S20 V5), 20 steps, no frames.
    ("fsf_G4_kxu_seedq", "fsf_G4_kxu_v250", {"seed_theta_peak"},
     FSF_RUN_KEYS),
    # V21-7: the identity twins, the parent with a 0.5 ms window.
    ("em78_id", "em78_G4_s18p_ctl", set(), {"end_time_s", "write_interval_s", "wall_budget_h"}),
    ("xu5_id", "xu5_g250", set(), {"end_time_s", "wall_budget_h"}),
    # V21-6 (S21 section 1.1, CE amendment of docket 20261005-1621 report 07): the 0.2 ms window
    # as a twin, because the runner has no end-time cap. Frames are the parent's.
    ("fsf_id", "fsf_G4_kxu_v250", set(), {"end_time_s", "write_interval_s", "wall_budget_h"}),
    # BATCH 71 (S22 section 7, the validation session): controls-only twins. Case 1
    # is fsf_G40_klo_v250 at 0.6 ms with fields every 0.2 ms; case 2 is
    # fsf_G4_kxu_r3_40 at 1.0 ms. Arms: A umfpack; E = A + OpenBLAS at 1 thread;
    # B = pardiso at 1 thread; C = pardiso (every default); D = C again; A0 = A on the
    # P2' library to 0.2 ms.
    ("S22v_G40_A", "fsf_G40_klo_v250", {"block_linear_solver"},
     {"end_time_s", "write_interval_s", "wall_budget_h"}),
    ("S22v_G40_E", "S22v_G40_A", {"block_solver_threads"}, set()),
    ("S22v_G40_B", "S22v_G40_A", {"block_linear_solver", "block_solver_threads"}, set()),
    ("S22v_G40_C", "S22v_G40_A", {"block_linear_solver"}, set()),
    ("S22v_G40_D", "S22v_G40_C", set(), set()),
    ("S22v_G40_A0", "S22v_G40_A", {"solver_library"}, {"end_time_s", "wall_budget_h"}),
    ("S22v_G4_A", "fsf_G4_kxu_r3_40", {"block_linear_solver"},
     {"end_time_s", "write_interval_s", "wall_budget_h"}),
    ("S22v_G4_C", "S22v_G4_A", {"block_linear_solver"}, set()),
    # BATCH 72 (S23 section 7, the validation): controls-only twins of the BATCH 69 loose
    # pair and the stiff control, each differing from its parent only in the clock budget
    # (the parents carry the 22 h budget of a serial UMFPACK run). (1') is (1) on the S22
    # library to 30 ms. No child names volumetric_tear_ratio: R_c is the solver's default.
    ("S23v_G4_r3", "fsf_G4_kxu_r3_40", set(), {"wall_budget_h"}),
    ("S23v_G4_r3_S22", "S23v_G4_r3", {"solver_library"}, {"end_time_s", "wall_budget_h"}),
    # Rev. 4.1: the parent is pinned to the S22 library, the twin runs the S23 build and carries the
    # sensitivity marker (the only child that may).
    ("S23v_G4_nor3", "fsf_G4_kxu_nor3_40", {"solver_library", "sensitivity_limit"}, {"wall_budget_h"}),
    ("S23v_G40", "fsf_G40_klo_v250", set(), {"wall_budget_h"}),
    # BATCH 73 (production, Alireza 2026-10-08: "both 40 ms. both in one session with 2
    # concurrency"; docket 20261008-1507-run081155-b72-s23-validation, case-engineer 05):
    # the loose clot repeats S23v_G4_r3 (already 40 ms, 11 h cap: no key differs, so the pair
    # names none); the stiff clot is S23v_G40 extended from 25 to 40 ms with an 18 h cap.
    ("P73_G4_r3_40", "S23v_G4_r3", set(), set()),
    ("P73_G40_40", "S23v_G40", set(), {"end_time_s", "wall_budget_h"}),
    # BATCH 74 (D74, the passive intact-network reference; design 2026-10-09-D74-passive-intact-reference.md
    # rev. 2 section 3, Alireza 2026-10-09: "Approve; run it alone"): the loose clot again, S23v_G4_r3 byte for
    # byte under a diagnostic id (already 40 ms, 11 h cap: no key differs, so the pair names none). The
    # passive field belongs to the BUILD; no dictionary key is added, read or refused for it.
    ("D74_refI", "S23v_G4_r3", set(), set()),
    # BATCH 75 (D75, the re-run of the D74 measurement on rev. 3.1; design 2026-10-09-D74-passive-intact-reference.md
    # rev. 3.1 sections 3-4, APPROVED by Alireza 2026-10-09: "Approve; rebuild and re-run (Recommended)"; docket
    # 20261009-0955-run100437-b74-d74-refI, case-engineer 04): D74_refI's dictionary again, S23v_G4_r3 byte for byte
    # under a NEW id (D74_refI stays as BATCH 74's record). Only the BUILD differs from BATCH 74's (the rupture
    # transfer and the emptying row); no dictionary key is added, read or refused for it.
    ("D75_refI", "S23v_G4_r3", set(), set()),
    # B76-OFF (S25 design rev. 2.2 section 7, change 1 ADAPTED): P73_G4_r3_40's case to 30 ms by two binaries. B (the S25 build) differs from
    # P73_G4_r3_40 in the end time alone; A differs from B in the binary alone (solver_library baseline = release-e2a57db1).
    ("B76_OFF_B", "P73_G4_r3_40", set(), {"end_time_s"}),
    ("B76_OFF_A", "B76_OFF_B", {"solver_library"}, set()),
    # B76-5a (S25 design rev. 2.2 section 7): the Richardson pair differs ONLY in the wave-CFL coefficient.
    ("S25_5a_tan_half", "S25_5a_tan", {"elastic_courant"}, set()),
    # B76-RT (case-engineer 09d): the RT-1 restart pairs. A is the parent child with an every-step write and a step stop
    # (no frames, which would change dt); B is A plus the restart keys, so A and B generate the SAME dictionaries.
    ("RT_P73_A", "P73_G4_r3_40", set(), {"end_time_s", "wall_budget_h", "frame_interval_s", "frame_fields",
                                         "write_every_step", "stop_after_step"}),
    ("RT_P73_B", "RT_P73_A", set(), {"restart_from_child", "restart_index"}),
    ("RT_5a_A", "S25_5a_tan", set(), {"end_time_s", "wall_budget_h", "frame_interval_s", "frame_fields",
                                      "write_every_step", "stop_after_step"}),
    ("RT_5a_B", "RT_5a_A", set(), {"restart_from_child", "restart_index"}),
    # BATCH 78 (S25.1 re-check; design 2026-10-13-S25.1-restart-oldtime-and-instruments.md rev. 2 section D; docket 20261013-1405, case-engineer 06): ONE session, sequential.
    # B78-OFF: P73_G4_r3_40 to 18 ms by two binaries. B (the S25.1 build) differs from the parent in the end time and in the write interval (6 ms: 18 ms is not a whole number of the
    # parent's 5 ms, and frame_output_refusal needs the end time to be a write time); A differs from B in the binary alone (solver_library baseline = release-e2a57db1).
    ("B78_OFF_B", "P73_G4_r3_40", set(), {"end_time_s", "write_interval_s"}),
    ("B78_OFF_A", "B78_OFF_B", {"solver_library"}, set()),
    # B78-CTL: the same dictionary twice (S25.1 against S25.1): 84 steps, one full write at 0.4 ms. CTL_2 differs from CTL_1 in no key.
    ("B78_CTL_1", "B78_OFF_B", set(), {"end_time_s", "write_interval_s"}),
    ("B78_CTL_2", "B78_CTL_1", set(), set()),
    # B78-RT_5a: BATCH 76's RT_5a_A / RT_5a_B dictionaries under new ids (B76's pre-registration stays on the old ones).
    ("B78_RT_5a_A", "RT_5a_A", set(), set()),
    ("B78_RT_5a_B", "B78_RT_5a_A", set(), {"restart_from_child", "restart_index"}),
    # S26 (solver-engineer 08b, CE ruling 2026-10-17 point 3): the Colab-only checks of BATCH 84 launch 1. The do-nothing child is
    # B79_Y_GATE's dictionaries with the 15-step stop, its backstop, a short wall budget and its role; the restart pair is
    # RT_5a_A / RT_5a_B under new ids (B76's pre-registration stays on the old ones); the injection child is the pair's B plus the
    # two injection keys.
    ("S26_DN_B79", "B79_Y_GATE", {"s26_colab_check"}, {"stop_after_step", "end_time_s", "wall_budget_h", "role"}),
    ("S26_RT_5a_A", "RT_5a_A", set(), set()),
    ("S26_RT_5a_B", "RT_5a_B", set(), {"restart_from_child"}),
    ("S26_RT_5a_INJ", "S26_RT_5a_B", {"s26_colab_check", "s26_inject_rate_factor"}, set()),
    # (BATCH 85's S261_* pairs were retired with the saddle kind, BATCH 86: those children reproduce from release cc301b39.)
    # S37 run 1 (BATCH 95; design 2026-11-21-S37-continuous-skeleton-lumen-transition.md rev. 2 section 7): the three fixed-step readers that REPEAT FD_8 / FD_7 / FD_6 on the S37 build name them (repeats_child) and differ in
    # nothing else but prose (and, for S37_6, the 50 steps against FD_6's 200); S37_2 is S37_8 at 2e-6; the adaptive children are one warm-up's write read at the series' step; every shipped arm differs from its S37 twin
    # in the library alone; START_S37 is MCA_S29's dictionary with the 60-step stop.
    ("S37_8", "FD_8", {"repeats_child"}, {"role"}),
    ("S37_7", "FD_7", {"repeats_child"}, {"role"}),
    ("S37_6", "FD_6", {"repeats_child", "restart_probe_steps", "stop_after_step", "wall_budget_h"}, {"role"}),
    ("S37_2", "S37_8", {"fixed_delta_t_s"}, {"repeats_child", "role"}),
    ("B_FREE", "S37_FREE", {"solver_library"}, {"role"}),
    ("S37_FREE_3373", "S37_FREE", {"restart_source_index", "restart_state_release", "stop_after_step"}, {"role"}),
    ("B_FREE_3373", "S37_FREE_3373", {"solver_library"}, {"role"}),
    ("START_S37", "MCA_S29", {"stop_after_step"}, {"role", "wall_budget_h", "price_basis", "end_time_s"}),
    ("START_B", "START_S37", {"solver_library"}, {"role"}),
)


def fsf_parent_check(children: dict) -> None:
    """BATCH 68 design section 6 item 1 on the CONTROLS entries: each child
    differs from its batch-63 parent only in its named keys, and in each."""
    for ctl, ref, switches, run in FSF_PARENT_PAIRS:
        if ctl not in children:
            continue
        if ref not in children:
            raise ValueError(
                f"FSF parent check: {ctl}'s parent {ref} is missing from "
                f"the controls.")
        got = {k for k in _flat_diff(children[ctl], children[ref])
               if not k.startswith("_")}
        extra = sorted(got - (switches | run | {"child_id", "expectation"}))
        if extra:
            raise ValueError(
                f"FSF parent check: {ctl} differs from {ref} in "
                f"{', '.join(extra)} -- beyond its named keys "
                f"{', '.join(sorted(switches | run))} (BATCH 68 design "
                f"section 6).")
        missing = sorted((switches | run) - got)
        if missing:
            raise ValueError(
                f"FSF parent check: {ctl} does not differ from {ref} in its "
                f"named key {', '.join(missing)}.")


# THE FRAME FIELDS (BATCH 68 design section 3; red team 01 changes 3 and 8):
# a writeObjects function object writes ONLY these between the full writes.
# Derived from what each reader opens at EVERY written time, not from a list:
#   q        free_shell_timeseries.py field_states (L433, L438: the clot is
#            q < 0.5); clog_animation.py L57, L82; assess_case.py
#            transport_measurement's per-write loop (L4382 clot_geometry ->
#            phase_c L3868-3874: q, since this solver writes no c after 0/);
#            render_sweep_animation.py L454 (--g-shade mask) and the q views
#   p        clog_animation.py L81 (the pressure panel)
#   U        render_returned_run.sh L166-167 (flowLines, flowVectors)
#   Vs       render_returned_run.sh L60, L168-169 (Vs, clotLines, clotVectors)
#   clotDrag render_returned_run.sh L60 (clotDrag view)
#   poroPerm render_returned_run.sh L60 (poroPerm view)
#   Gfield   render_returned_run.sh L161, L211 (--g-shade on every view
#            but clotDrag) -> render_sweep_animation.py L453-454
#   Us       archive_openfoam_evidence.py L78 (a written time counts only if
#            it has Us) and L95-97 (the per-write max |Us| tail series)
# Not per-write: the archive's requested_fields are taken per field where
# present (archive L138-140); assess_child's final-state reads (L4813-4830)
# take dirs[-1], which is a FULL write on every stop (endTime is a multiple
# of write_interval_s, refused below; stopAtClockTime and stopAtFile act
# writeNow); xu2017_report, occlusion_measurement and tear_measurement are
# gated to other series (assess_case.py L4796, L4785-4790, L3995).
FRAME_FIELDS_REQUIRED = {
    "q": "free_shell_timeseries.py L433/L438; clog_animation.py L57/L82; "
         "assess_case.py L4382->L3868; render_sweep_animation.py L454",
    "p": "clog_animation.py L81",
    "U": "render_returned_run.sh L166-167",
    "Vs": "render_returned_run.sh L60, L168-169",
    "clotDrag": "render_returned_run.sh L60",
    "poroPerm": "render_returned_run.sh L60",
    "Gfield": "render_returned_run.sh L161, L211",
    "Us": "archive_openfoam_evidence.py L78, L95-97",
}
FRAME_KEYS = ("frame_interval_s", "frame_fields")


def _is_multiple(a: float, b: float) -> bool:
    n = a / b
    return round(n) >= 1 and abs(n - round(n)) <= 1e-9 * max(1.0, n)


def frame_output_refusal(child: dict, series: dict) -> None:
    """Every way the BATCH 68 frame output could silently lose what a reader
    needs, or lose the full final write (design section 3, section 6 item 2).
    Applied to EVERY child: the keys are refused where they would be inert."""
    cid = child["child_id"]
    named = [k for k in FRAME_KEYS if k in child]
    if not named:
        return
    if len(named) != len(FRAME_KEYS):
        raise ValueError(
            f"{cid}: frame_interval_s and frame_fields go together; "
            f"{named[0]} alone would be silently inert.")
    if "wall_budget_h" not in child or not series.get("step1_watcher"):
        raise ValueError(
            f"{cid}: the frame function object is written into the "
            f"wall-budget functions block of a step1_watcher series; here "
            f"frame_interval_s would be silently inert.")
    fields = child["frame_fields"]
    if not isinstance(fields, list) or not all(isinstance(f, str) for f in fields) \
            or len(set(fields)) != len(fields):
        raise ValueError(f"{cid}: frame_fields must be a list of distinct field names.")
    missing = [f for f in FRAME_FIELDS_REQUIRED if f not in fields]
    if missing:
        raise ValueError(
            f"{cid}: frame_fields lacks {', '.join(missing)}, which "
            + "; ".join(f"{f} is read at every write by {FRAME_FIELDS_REQUIRED[f]}"
                        for f in missing)
            + " (BATCH 68 design section 3).")
    fi = child["frame_interval_s"]
    wi = child.get("write_interval_s", series["write_interval_s"])
    end = child.get("end_time_s", series["end_time_s"])
    if isinstance(fi, bool) or not isinstance(fi, (int, float)) or not fi > 0:
        raise ValueError(f"{cid}: frame_interval_s must be a positive number of seconds.")
    if not _is_multiple(wi, fi):
        raise ValueError(
            f"{cid}: write_interval_s {wi} is not a whole number of frames "
            f"({fi}); every full write must also be a frame time.")
    # THE FULL FINAL WRITE AT endTime. OF-13 writes at a step only when
    # writeTime_ is set (Time.C L1199-1210, adjustableRunTime: the write
    # index advances) or on a writeNow stop (L1252-1255); reaching endTime
    # sets neither (L1245-1260), so an endTime that is not a whole number of
    # write intervals ends on a FRAME-ONLY directory and every final-state
    # read comes back empty.
    if not _is_multiple(end, wi):
        raise ValueError(
            f"{cid}: end_time_s {end} is not a whole number of write "
            f"intervals ({wi}); the run would end without a full write.")


# S25 B76-RT (case-engineer 09d; design 2026-10-10-S25-arteriole-bundle rev. 2.2 section 7 B76-RT and section 2C; numerics 01 Q1):
# RT-1, the restart test, as TWO children per pair that run in ONE session, in order (B reads A's output):
#   A  (write_every_step, stop_after_step S): a cold start that writes a FULL time directory at EVERY step and stops
#      after step S = N0 + 5;
#   B  (the same keys, plus restart_from_child A and restart_index N0): restarts from A's directory whose
#      uniform/time index is N0 and stops after the same step S.
# THE STOP. dt is adaptive (the point of RT-1b), so the step at which a time-based endTime is reached is not known
# offline. A step-count stop is a stopAtFile function object (the route the step-1 watcher uses, proven in returned
# runs: stopWatcher / log "stopAtFile(timeIndex=N)") named `stopAfterStep`, whose watch file scripts/step_stop_watcher.py
# touches when the solver logs PHASE_CLOT_DT step=S-1: OF-13 then notices it at the start of step S (Time::run executes
# the function objects, Time.C L898-920) and the writeNow of step S is the last (measured: fs_G4_kxu_v250 logged
# "stopping now" at timeIndex 7865 and ran step 7866). end_time_s and wall_budget_h are only the BACKSTOP if the watcher
# never touches the file, and the output guard prices S + S25_RT1_OVERSHOOT writes, not the backstop.
S25_RT1_KEYS = ("write_every_step", "stop_after_step", "restart_from_child", "restart_index")
S25_RT1_STEPS = 5               # B runs this many steps after the restart (design s7 B76-RT, "runs 5 steps")
S25_RT1_OVERSHOOT = 3           # steps beyond S the output guard still prices (a late watcher costs one)
S25_RT1_WALL_BUDGET_MAX_H = 0.5  # the backstop: 0.5 h is ~530 steps at 3.4 s; larger is refused
# purgeWrite: OF-13 keeps only the last K written time directories. A writes every step, but only N0..S are read, so
# K bounds the return (K x ~37 MB, not S x 37 MB). A late watcher makes A run to S + k; N0 = S - STEPS survives while
# K >= STEPS + 1 + k, so K must cover the overshoot the guard prices.
S25_RT1_PURGE_WRITE = 10
assert S25_RT1_PURGE_WRITE >= S25_RT1_STEPS + 1 + S25_RT1_OVERSHOOT + 1


def _plain_int(v) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def rt1_refusal(child: dict, series: dict, by_id: dict) -> None:
    """Every way the RT-1 keys could be silently inert, unbounded, or not a restart of the child they name.
    Applied to EVERY child: the keys are refused where nothing would read them."""
    named = [k for k in S25_RT1_KEYS if k in child]
    if not named:
        return
    cid = child["child_id"]
    if child.get(RESTART_KIND_KEY) == "adaptive_dt":
        return adaptive_dt_refusal(child, series, by_id)      # S37 run 1: an adaptive-step restart of a fixed_dt warm-up's write
    if child.get(RESTART_KIND_KEY) == "fixed_dt":
        return fixed_dt_refusal(child, series, by_id)      # the fixed_dt probe (warm-up or reading child): its own keys, never RT-1's pair rules
    if isinstance(child.get("stop_after_step"), dict):
        return y_rt_leg_refusal(child, series)
    if child.get(S26_CHECK_KEY) == "do_nothing":
        return      # S26: stop_after_step alone (no write_every_step); s26_colab_check_refusal, run just before, holds its keys
    if child["series"] in Y_WIDE_SERIES and "write_every_step" not in child and _plain_int(child.get("stop_after_step")) and "restart_from_child" not in child:
        return      # BATCH 86: the dry-run children stop after a step count and write on the child's schedule; y_wide_child_refusal holds their keys
    if "write_every_step" not in child or "stop_after_step" not in child:
        raise ValueError(
            f"{cid}: write_every_step and stop_after_step go together ({', '.join(named)} alone would be silently "
            f"inert or write every step without a stop); both are required for an RT-1 child.")
    if child["write_every_step"] is not True:
        raise ValueError(f"{cid}: write_every_step must be true (got {child['write_every_step']!r}); false would be inert.")
    stop = child["stop_after_step"]
    if not _plain_int(stop) or stop < S25_RT1_STEPS + 1:
        raise ValueError(
            f"{cid}: stop_after_step {stop!r} must be an integer of at least {S25_RT1_STEPS + 1} (N0 >= 1 plus "
            f"{S25_RT1_STEPS} steps).")
    wh = child.get("wall_budget_h")
    if isinstance(wh, bool) or not isinstance(wh, (int, float)) or not 0 < wh <= S25_RT1_WALL_BUDGET_MAX_H:
        raise ValueError(
            f"{cid}: an RT-1 child needs wall_budget_h in (0, {S25_RT1_WALL_BUDGET_MAX_H}] h: it is the backstop that "
            f"bounds the every-step output if the step watcher never touches its file (got {wh!r}).")
    if "end_time_s" not in child:
        raise ValueError(f"{cid}: an RT-1 child names its own end_time_s (the backstop), not the series'.")
    if "frame_interval_s" in child or "frame_fields" in child:
        raise ValueError(
            f"{cid}: frames are written at adjustableRunTime, which shortens dt to hit the frame times; an RT-1 child "
            f"writes every step and must keep the free dt sequence, so it carries no frame keys.")
    has_from, has_idx = "restart_from_child" in child, "restart_index" in child
    if has_from != has_idx:
        raise ValueError(f"{cid}: restart_from_child and restart_index go together (one alone is silently inert).")
    if not has_from:
        return
    a_id, n0 = child["restart_from_child"], child["restart_index"]
    if not isinstance(a_id, str) or a_id not in by_id or a_id == cid:
        raise ValueError(f"{cid}: restart_from_child {a_id!r} must be another child_id of the controls.")
    a = by_id[a_id]
    if not _plain_int(n0) or n0 < 1 or stop - n0 != S25_RT1_STEPS:
        raise ValueError(
            f"{cid}: restart_index {n0!r} must be an integer >= 1 with stop_after_step {stop} - restart_index == "
            f"{S25_RT1_STEPS} (RT-1 runs {S25_RT1_STEPS} steps after the restart).")
    for k in ("write_every_step", "stop_after_step"):
        if a.get(k) != child[k]:
            raise ValueError(
                f"{cid}: its source {a_id} has {k} {a.get(k)!r}, not {child[k]!r}: A writes a full directory at every "
                f"step up to the same stop step, or there is no N0 directory to restart from.")
    if "restart_from_child" in a:
        raise ValueError(f"{cid}: its source {a_id} is itself a restart; RT-1 is one A and one B.")
    if a.get("series") != child.get("series"):
        raise ValueError(f"{cid}: its source {a_id} is in series {a.get('series')!r}, not {child.get('series')!r}.")
    if a.get("solver_library") != child.get("solver_library"):
        raise ValueError(f"{cid}: its source {a_id} runs another solver library; a restart under another binary is not RT-1.")


# S28 R5 (design 2026-10-21-S28-torn-bound.md, the in-vivo restart probes): a RESTART PROBE is a child of the wide series that restarts, from ANOTHER session's tarball, the
# state of a production child and runs a few steps of it. It names that child (restart_source_child), the uniform/time index of the write it restarts from
# (restart_source_index, from the returned run's log and uniform/time) and the number of steps it runs (restart_probe_steps); its stop_after_step is the index it stops at, and
# is therefore DERIVED: restart_source_index + restart_probe_steps. Its dictionaries are the source's but for run control (the step stop and a short wall budget), which
# restart_driver.py ignores and nothing else; so every physics key must equal the source's, here. restart_driver.py reads restart_source_child (extract: the tarball child
# the probe's state is read from) and restart_source_index (restart: the write chosen must be that index); the wide pricing reads restart_probe_steps.
RESTART_PROBE_KEYS = ("restart_source_child", "restart_source_index", "restart_probe_steps")
# the keys a probe may differ from its source in: identity, prose, and the run control. Everything else (every dictionary-determining key, the schedule, the end time) is equal.
RESTART_PROBE_FREE = {"child_id", "role", "expectation", "stop_after_step", "wall_budget_h", "price_basis"} | set(RESTART_PROBE_KEYS)
RESTART_PROBE_MIN_STEPS = 50          # the pass rule (R5') compares steps 2-10 with steps 41-50; fewer steps have no second window
RESTART_PROBE_WALL_BUDGET_MAX_H = 1.0  # S32 probes (docket 20261116-2150-case-s32-restart-probes, ruling 4): the build's cost per step is not known; 75 steps at the old run's 23.12 s/step (the slower window) is 0.48 h, 2x the old rate is 0.96 h. Probes only; every other dry-run child keeps S25_RT1_WALL_BUDGET_MAX_H

# S33 (case design 2026-11-18 section 4 item 2): a restart that differs from its source in a DECLARED way. `restart_kind` names it; with no kind, everything above is today's, byte for byte.
# step_halved: the child may differ from its source in exactly three keys (max_co, max_delta_t_s, be_accuracy_epsilon: restart_driver.py masks controlDict maxCo and maxDeltaT and
# phaseClotProperties beAccuracyEpsilon), none larger than the source's and at least one smaller; its wall backstop is 1.5 h (two start-ups and up to 220 steps at the Xeon's 16 s).
RESTART_KIND_KEY = "restart_kind"
# fixed_dt (probe design 2026-11-19-probe-held-clot-fixed-dt.md rev. 2, section 6; build report research/investigations/20261119-1808-b88l3-mca-nt-stall/07-case-engineer-probe-build.md): a restart that imposes a FIXED
# time step (`adjustTimeStep no; deltaT <fixed_delta_t_s>`), no solver change. Two roles, one kind: the WARM-UP (a restart probe of a production child's tarball state: restart_source_child, restart_source_index,
# restart_probe_steps, stop_after_step; writes one full set at its stop) and the READERS (REV. 3: a tarball restart of the WARM-UP's returned write, restart_source_child = the warm-up and restart_source_index its write,
# restart_probe_steps, stop_after_step; write_every_step true: a full write every step, purgeWrite 10; restart_state_release "s34": the state was written by S34). The sibling-reader role of rev. 2 (restart_from_child,
# restart_index: a restart from a sibling's directory of the same session) is DELETED: a fixed_dt child is ONE role, refused with those keys. fixed_dt is the ONE deliberate exception to S34 design
# 2026-11-19-content-passengers section 5 ("a run must start from t = 0": a restart from a present-release write imports its fringe ratios): a restart from a state written by an earlier release is allowed under this kind
# and refused under every other (restart_driver.py s34_state_refusal); a child that declares restart_state_release "s34" is NOT exempt: its state must carry the S34 markers.
FIXED_DT_KEY = "fixed_delta_t_s"
# (FIXED_DT_MAX_S = 1e-5, MCA_NT's dtFluidCo / 5, is DELETED by the S41 build (design 2026-11-27-S41-two-part-transient-bound.md rev. 2.1 sec. 7 Stage 0: fixed steps 5e-7 to 5e-5 s from W86's write): a fixed step
# is capped by the max_delta_t_s its source ran under (the ceiling the state was made at; W86 5e-5 s), read in fixed_dt_refusal.
FIXED_DT_GATE_LIBRARIES = ("s37",)          # S41 Stage 0 (BATCH 99): the reference library a fixed_dt WARM-UP may name (release ce33af99 = today's solver; W86 ran it)
FIXED_DT_READER_MIN_STEPS = 50             # the matched-time windows (5e-8 steps 40-50 against 5e-7 steps 4-5) need 50 records
FIXED_DT_WARMUP_WALL_MAX_H = 2.5           # design section 6: the warm-up 1.84-2.02 h on a Xeon
FIXED_DT_READER_WALL_MAX_H = 2.0           # the reading children: FD_6 1.13-1.38 h on a Xeon (design rev. 3 R3.8), a 2.0 h backstop (break-even write about 20 s a step)
FIXED_DT_READER_OWN_KEYS = ("write_every_step",)
REPEATS_KEY = "repeats_child"       # S37 run 1: a fixed_dt reader that repeats an earlier reader's reading on the current build; read by fixed_dt_refusal (the twin rule) and by assess_case (which pinned reference series it is compared with)
STATE_RELEASE_KEY = "restart_state_release"   # read by restart_driver.py (s34_state_refusal) and by fixed_dt_refusal; child.json carries it
STATE_RELEASE_VALUES = ("s34", "s33")       # s34: the state was written by S34 (its markers are required); s33: the copied start of the warm-up's own session, written by S33 (restart_driver.py proves it, s33_state_proof)
FIXED_DT_READER_PRICE_RUN = "20261120-205355"   # the returned run whose FD_W write (index 3948) the readers restart from: a reader's restart_price.source must name it (design rev. 3 R3.5 row 8)
# adaptive_dt (S37 run 1, BATCH 95; design 2026-11-21-S37-continuous-skeleton-lumen-transition.md rev. 2 section 7): a restart of a fixed_dt warm-up's returned write at the series' OWN adaptive step (`adjustTimeStep yes`, the
# step the production children run), restart_probe_steps steps, no per-step writes. The dictionaries are the warm-up's but for the step control (restart_driver.py masks adjustTimeStep and deltaT, as for fixed_dt, and
# checks that the case says `adjustTimeStep yes`). The child declares the release of its state: "s34" for a write the warm-up's own session wrote (index above the warm-up's restart_source_index), "s33" for the copied start
# (index equal to it: MCA_NT's stall state, written by S33), which restart_driver.py admits only on the proof of s33_state_proof. A child may differ from its warm-up in solver_library (the shipped arm runs the s36 library).
ADAPTIVE_DT_MIN_STEPS = 300                # G9 / G10 read the median dt over steps 200-300 of the restart
ADAPTIVE_DT_WALL_MAX_H = 2.0               # 300 steps: 1.31 h at the brief's 15.7 s a step, 2.6 h at the 31 s of a write every step (the cap is the 15.7 s rate with a 1.5x margin)
ADAPTIVE_DT_LIBRARIES = ("s36",)           # the one library an adaptive_dt (or S37 start) child may name
GATE_LIBRARIES = ("s37",)                  # S40 G40-6 (BATCH 98): the libraries a cold-start step-count child (stop_after_step, no restart key) of a wide series may name besides ADAPTIVE_DT_LIBRARIES
RESTART_KINDS = {"step_halved": {"keys": ("max_co", "max_delta_t_s", "be_accuracy_epsilon"), "wall_budget_max_h": 1.5},
                 "fixed_dt": {"keys": (FIXED_DT_KEY, "restart_price", "child_cap_gib", "solver_library", "end_time_s"), "wall_budget_max_h": FIXED_DT_WARMUP_WALL_MAX_H},      # solver_library and end_time_s: the warm-up's (fixed_dt_refusal; S41 Stage 0)
                 "continuation": {"keys": ("end_time_s", "write_interval_s"), "wall_budget_max_h": 11.0},
                 "bc_change": {"keys": ("end_time_s", "write_interval_s"), "wall_budget_max_h": 20.0},
                 "tear_layer": {"keys": ("end_time_s", "write_interval_s"), "wall_budget_max_h": 2.0},      # S50 probe (D10, design D-b (0)): tear_layer_restart_refusal holds it; 2.0 h = 6.5 x W86_M22_E's 1114 s for 24.2 -> 36.3 ms (design D-b, log ClockTime)      # BATCH 113 (arm design Rev 4 sec. 3, 6: F --time 20 h): bc_change_refusal holds it (it is no probe)      # S41 W86_S41C: continuation_refusal holds it (it is no probe); W86_TC adds solver_library s37 there
                 "adaptive_dt": {"keys": (FIXED_DT_KEY, "restart_price", "child_cap_gib", "solver_library"), "wall_budget_max_h": ADAPTIVE_DT_WALL_MAX_H},      # the last two are output-pricing keys, not physics: the series' 3.0 GiB child cap applies
                 # probe_arm (BATCH 96, design research/designs/2026-11-24-probe-late-slide.md rev. 1 + rev. 1a section 1-2, 7, 8): a tarball restart of the production child MCA_TT_S36_R18's write 1370 (D, run 20261120-205849) that differs from it in AT MOST ONE
                 # arm key (tau_v_s x2.00, tear_indicator_min 0.5, solver_library s36) and in the extra movie fields it writes (movie_extra_fields); restart_state_release "s34" is REQUIRED (D's log carries the S34 markers). One measuring child at a time: the keys are read by
                 # y_wide_function_objects (movie_extra_fields), by the phaseClotProperties writer (tear_indicator_min -> tearIndicatorMin; tau_v_s -> networkViscosityTau) and by restart_driver.py (the declared differences); probe_arm_refusal holds every rule.
                 "probe_arm": {"keys": ("tau_v_s", "tear_indicator_min", "solver_library", "movie_extra_fields", STATE_RELEASE_KEY), "wall_budget_max_h": 3.5},
                 "s46_arm": {"keys": (FIXED_DT_KEY, "skeleton_law", "skeleton_law_coeffs", "cell_set_probe_file", "s46_arm", STATE_RELEASE_KEY), "wall_budget_max_h": 2.0},
                 # s47_arm (S47; design research/designs/2026-12-05-S47-step-cost-savings-and-benchmark.md sections 5 and 6): a SIBLING of s46_arm (that kind and its Gate 3 reader stay as they are). s47_arm_refusal holds the ten rows.
                 "s47_arm": {"keys": (FIXED_DT_KEY, "cell_set_probe_file", "s47_arm", STATE_RELEASE_KEY, "n_phase_corrector_count", "block_solver_threads", "solver_library", "linear_system_steps"), "wall_budget_max_h": 1.0},
                 # s48_arm (S46 stage 2 cost gate, BATCH 109 launch 1; design research/designs/2026-12-06-S46-stage2-fibre-network-production.md section 10.1): a sibling of s47_arm whose arms also name the LAW and kappa (as s46_arm's do); s48_arm_refusal holds the five rows.
                 "s48_arm": {"keys": (FIXED_DT_KEY, "skeleton_law", "skeleton_law_coeffs", "s48_arm", STATE_RELEASE_KEY, "n_phase_corrector_count", "solver_library", "tear_stretch_measure"), "wall_budget_max_h": 0.5}}
PROBE_ARM_KIND = "probe_arm"
# s46_arm (S46 stage 1, Gate 3; design research/designs/2026-12-04-S46-fibre-network-volume-law.md sections 5 and 9, build report research/investigations/20261204-1015-np-tension-volume-loss/25-case-engineer-gate-children.md):
# a tarball restart of the production child W86_M22's write at uniform/time index 1034 (t 0.0242 s, run 20261202-215401: uniform/time `index 1034`, `deltaT 4.80277e-05`) that differs from it in AT MOST the declared keys below: the
# law (skeleton_law fibreNetwork or LT), the packing stiffness (skeleton_law_coeffs.kappa, 0.33), the fixed step (fixed_delta_t_s 4.8e-05) and the Gate 3 cell-set file (cell_set_probe_file). Only the six (law, kappa, steps) rows of S46_ARM_ROWS exist.
S46_ARM_KIND = "s46_arm"
S46_ARM_SOURCE = ("W86_M22", 1034)
S46_ARM_RELEASE = "s34"                       # M22's log carries the S34 markers (release cc191c2c); restart_driver.py requires them
S46_PROBE_KEY = "cell_set_probe_file"         # -> phaseClotProperties cellSetProbeFile (the solver's E11 entry); a relative path is resolved against the case directory
S46_PROBE_FILE = "constant/s46Gate3Cells.txt"
S46_PROBE_SOURCE = "s46Gate3Cells.txt"       # in the main case's constant/, copied into every arm's constant/ (the list of research/investigations/20261204-1015-np-tension-volume-loss/probes/na16_edge_cells.txt plus the `# nCells 140250` header the solver demands)
S46_FIXED_DT_S = 4.8e-05                      # design section 5 Gate 3: 48 us, 75 fixed steps
S46_KAPPA_ARM = 0.33
# (law, kappa, restart_probe_steps, fixed_delta_t_s or None): B0 today's law, the ORIGINAL controlDict, 10 adaptive steps; B / B2 today's law at 48 us, 75 steps; A fibreNetwork at kappa 0.33; C today's law at kappa 0.33
S46_ARM_ROWS = {"B0": (S25_LT, 0.98, 10, None), "B": (S25_LT, 0.98, 75, S46_FIXED_DT_S), "B2": (S25_LT, 0.98, 75, S46_FIXED_DT_S),
                "A": (S25_FN, S46_KAPPA_ARM, 75, S46_FIXED_DT_S), "C": (S25_LT, S46_KAPPA_ARM, 75, S46_FIXED_DT_S)}
S46_ARM_KEY = "s46_arm"                       # the arm's name (B0 B B2 A C), read by assess_case's Gate 3 reader and by the refusal below
S46_ARM_WALL_MAX_H = 2.0                      # = RESTART_KINDS["s46_arm"]; design section 10.4 (rev. 4): arm A's wall budget is 2.0 h (about 30 to 37 s a step, the memo hit rate SUSPECTED)
# s47_arm (S47 digit gate BATCH 107, cores test and benchmark BATCH 108; design research/designs/2026-12-05-S47-step-cost-savings-and-benchmark.md sections 2.3-2.5, 5 and 6; build report
# research/investigations/20261204-2130-step-cost/18-case-engineer-s47-build.md): ten tarball restarts of W86_M22's write at uniform/time index 1034 (the S46 source), every one at the fixed 48 us step, that differ from M22
# only in the declared keys: the number of phase passes (n_phase_corrector_count -> nPhaseCorrectors), the solver threads (block_solver_threads -> blockSolverThreads), the cell-set file (G0 has none: release e8ed9d27 reads no such
# entry), the solver library (s46 / s45: child.env) and the steps at which the runner asks for the linear system (linear_system_steps; read by the runner only, child.json).
S47_ARM_KIND = "s47_arm"
S47_ARM_KEY = "s47_arm"
S47_PASSES_KEY = "n_phase_corrector_count"
S47_DUMP_KEY = "linear_system_steps"
S47_ARM_SOURCE = S46_ARM_SOURCE
# arm -> (restart_probe_steps, phase passes declared, solver_library or None, block_solver_threads or None, linear_system_steps or None, carries the Gate 3 cell-set file)
#   G0  release e8ed9d27, 2 passes, 20 steps: Gate 2b on a torn state (OI-175); its card holds nothing that binary does not read, so no cell-set file
#   GA / GC  release 8296be69, 2 passes, 40 steps (the binary before S47; the repeat brackets GB)      GB  S47, 1 pass, all three savings      GD  as GB at 2 solver threads (the round-off control)      GX  S47 at 2 passes (items 2.1 and 2.2 only), 5 steps
#   AB0  S47 matrix child: 1 thread, 6 steps, the system written at the listed steps (absolute step indexes)      AB1 / AB3  1 thread, 31 steps      AB2  every physical core (no block_solver_threads: MKL_NUM_THREADS), 31 steps
S47_ARM_ROWS = {"G0": (20, 2, "s45", None, None, False), "GA": (40, 2, "s46", None, None, True), "GB": (40, 1, None, None, None, True), "GC": (40, 2, "s46", None, None, True),
                "GD": (40, 1, None, 2, None, True), "GX": (5, 2, None, None, None, True),
                "AB0": (6, 1, None, 1, (1036, 1040), True), "AB1": (31, 1, None, 1, None, True), "AB2": (31, 1, None, None, None, True), "AB3": (31, 1, None, 1, None, True)}
# s48_arm (S46 stage 2 cost gate, BATCH 109 launch 1; design research/designs/2026-12-06-S46-stage2-fibre-network-production.md section 10.1, APPROVED by Alireza 2026-12-06 (docket research/investigations/20261204-1015-np-tension-volume-loss/ DECISIONS D6)):
# five tarball restarts of W86_M22's write at uniform/time index 1034 (the S46 and S47 source), every one at the fixed 48 us step, ONE phase pass (the S47 build's: the source's 2 is a declared difference), NO Gate 3 cell-set file ("Gate 3 probe OFF in every arm"), that
# differ from M22 only in the declared keys: the law and kappa (as s46_arm: skeleton_law, skeleton_law_coeffs.kappa), the phase passes (n_phase_corrector_count) and the solver library (s47 = release 34e5121e: child.env). Run in the controls' order B1, AP, B2, A0, B0P (the design's interleave).
S48_ARM_KIND = "s48_arm"
S48_ARM_KEY = "s48_arm"
S48_ARM_SOURCE = S46_ARM_SOURCE
S48_PASSES = 1
# arm -> (law, kappa, restart_probe_steps, solver_library or None); medians of steps 2-40 are the cost reading (A0's 10 steps are its C0 comparison with AP, steps 1-10)
#   B1, B2  today's law on the stage-2 build, 40 steps (the cost control, twice)      AP  A': the fibre-network law with C1-C3 on the stage-2 build, kappa 0.33, 40 steps      A0  the fibre-network law as built (release 34e5121e), kappa 0.33, 10 steps
#   B0P  B0': today's law on release 34e5121e, 40 steps (rule C-T: B1 = B0' in every non-timer token)      AT  A' with the tear measure `total` (design 4.3), 10 steps, the stage-2 build: the ONLY arm that carries tear_stretch_measure (`total`)
S48_ARM_ROWS = {"B1": (S25_LT, 0.98, 40, None), "AP": (S25_FN, S46_KAPPA_ARM, 40, None), "B2": (S25_LT, 0.98, 40, None), "A0": (S25_FN, S46_KAPPA_ARM, 10, "s47"), "B0P": (S25_LT, 0.98, 40, "s47"), "AT": (S25_FN, S46_KAPPA_ARM, 10, None)}
PROBE_ARM_SOURCE = ("MCA_TT_S36_R18", 1370)          # the child and the uniform/time index of its write at t 0.0242 s (D's log; design section 1)
PROBE_ARM_RELEASE = STATE_RELEASE_VALUES[0]           # "s34": rev. 1a item 1 requires exactly this
PROBE_ARM_TEAR_VALUE = 0.5                            # the solver's own fringe/bulk split (.C L4455); the one admissible value (design section 2)
PROBE_ARM_TAU_FACTOR = 2.0                            # B_TV2: tau_v_s x2.00 of D's (design section 1, the KV rate control)
PROBE_ARM_ONLY_KEYS = ("tear_indicator_min",)     # read by no other child: refused anywhere but a probe_arm child (restart_probe_refusal). movie_extra_fields left this tuple at S44: a cold-start wide child may name it too (movie_extra_refusal)
# the extra movie fields a probe_arm child may name -> (components, bytes of one write MEASURED on D's late write 0.0464 of run 20261120-205849, MCA_TT_S36_R18, tar member sizes; design 13 F8 3.23 / 2.98 / 12.28 MB). The upper price is
# 24 B per component per cell as the series' (WIDE_OUTPUT_BOUND_RATIO note, verification 14 A2). A field not listed cannot be priced and is refused.
PROBE_ARM_EXTRA_FIELDS = {"Dg": (1, 3230529), "ruptured": (1, 2984079), "be": (6, 12269658),
                          "thetaNetRef": (1, 3122964)}     # thetaNetRef (S44, W86_FS): the member of the returned W86_DT full write 0.0242 (run 20261130-235734, tar member 3,122,964 B; 0.0484: 3,122,489 B); movie_extra_fields serves a cold-start wide child too
PROBE_ARM_UPPER_BYTES_PER_COMPONENT_CELL = 24


def is_fixed_dt_reader(child: dict) -> bool:
    """A reading child of the fixed_dt probe: the kind plus write_every_step (a full write every step). The warm-up, which restarts from a production child, never carries it (fixed_dt_refusal)."""
    return child.get(RESTART_KIND_KEY) == "fixed_dt" and "write_every_step" in child


def restart_probe_wall_max_h(child: dict) -> float:
    """The wall backstop cap of a restart probe: 1.0 h, or its kind's (step_halved 1.5 h; fixed_dt 2.5 h for the warm-up, 1.5 h for a reading child)."""
    if is_fixed_dt_reader(child):
        return FIXED_DT_READER_WALL_MAX_H
    return RESTART_KINDS.get(child.get(RESTART_KIND_KEY), {}).get("wall_budget_max_h", RESTART_PROBE_WALL_BUDGET_MAX_H)


def _effective_step_key(child: dict, series: dict, key: str):
    """The value a child's dictionary gets for one of the three step keys: its own, else the series' (be_accuracy_epsilon has no series value: None = not written)."""
    return child[key] if key in child else series.get(key)


def restart_kind_refusal(child: dict, series: dict, src: dict) -> None:
    """restart_kind on a restart probe (restart_probe_refusal calls it once the probe's own keys hold): a known kind; each named step key a positive number, none above the source's effective value and
    at least one below it (a kind that declares a difference and has none would be silently inert); be_accuracy_epsilon named by the source too (restart_driver.py masks a key present once in both
    dictionaries, and an entry present in one only is a difference it cannot excuse)."""
    cid, kind = child["child_id"], child.get(RESTART_KIND_KEY)
    if kind not in RESTART_KINDS:
        raise ValueError(f"{cid}: restart_kind {kind!r} must be one of {sorted(RESTART_KINDS)}")
    if kind in ("fixed_dt", "adaptive_dt"):
        return          # its key and its roles are fixed_dt_refusal's / adaptive_dt_refusal's (rt1_refusal calls it first, on every child); the diff against the source is restart_probe_refusal's, with only the kind's key freed
    if kind == PROBE_ARM_KIND:
        return probe_arm_refusal(child, series, src)      # the diff against the source is restart_probe_refusal's, with only the kind's keys freed
    if kind == S46_ARM_KIND:
        return s46_arm_refusal(child, series, src)        # likewise
    if kind == S47_ARM_KIND:
        return s47_arm_refusal(child, series, src)        # likewise
    if kind == S48_ARM_KIND:
        return s48_arm_refusal(child, series, src)        # likewise
    lower = []
    for key in RESTART_KINDS[kind]["keys"]:
        mine, theirs = _effective_step_key(child, series, key), _effective_step_key(src, series, key)
        if key in child and (not _is_number(child[key]) or not math.isfinite(child[key]) or not child[key] > 0):
            raise ValueError(f"{cid}: {key} {child[key]!r} must be a positive number")
        if key == "be_accuracy_epsilon" and (mine is None) != (theirs is None):
            raise ValueError(f"{cid}: be_accuracy_epsilon is named by the child or by its source {src['child_id']}, not by both: the dictionaries would differ by an entry the restart cannot excuse")
        if mine is None:
            continue
        if mine > theirs:
            raise ValueError(f"{cid}: {key} {mine!r} is larger than its source's {theirs!r}: a step_halved restart may only lower the step keys")
        if mine < theirs:
            lower.append(key)
    if not lower:
        raise ValueError(f"{cid}: restart_kind {kind} names no step key below its source's (max_co, max_delta_t_s, be_accuracy_epsilon): the kind would be silently inert")


def s46_arm_refusal(child: dict, series: dict, src: dict) -> None:
    """The s46_arm kind (S46 stage 1 Gate 3, design section 5 and section 9 G10): a restart of W86_M22's write 1034 that names its arm (s46_arm B0 B B2 A C) and carries exactly that arm's row of S46_ARM_ROWS:
    the law, the packing stiffness kappa (the ONLY coefficient that may differ from the source's: E1 E2 D1 D2 and the tension three are equal, so G and every other coefficient is the same state's), the
    number of steps and the fixed step (B0 keeps the ORIGINAL adaptive controlDict: no fixed_delta_t_s). Every arm carries the Gate 3 cell-set file. The diff against the source in every other key is restart_probe_refusal's."""
    cid = child["child_id"]
    if (child["restart_source_child"], child["restart_source_index"]) != S46_ARM_SOURCE:
        raise ValueError(f"{cid}: an s46_arm child restarts {S46_ARM_SOURCE[0]}'s write at uniform/time index {S46_ARM_SOURCE[1]} (t 0.0242 s, run 20261202-215401); got {child['restart_source_child']!r} / {child['restart_source_index']!r}")
    if child.get(STATE_RELEASE_KEY) != S46_ARM_RELEASE:
        raise ValueError(f"{cid}: an s46_arm child must declare {STATE_RELEASE_KEY} {S46_ARM_RELEASE!r} (the source's log carries the S34 markers; restart_driver.py then requires them), got {child.get(STATE_RELEASE_KEY)!r}")
    arm = child.get(S46_ARM_KEY)
    if arm not in S46_ARM_ROWS:
        raise ValueError(f"{cid}: {S46_ARM_KEY} {arm!r} must be one of {sorted(S46_ARM_ROWS)} (the arms of Gate 3)")
    law, kappa, steps, dt = S46_ARM_ROWS[arm]
    if child.get("skeleton_law") != law:
        raise ValueError(f"{cid}: arm {arm} runs skeleton_law {law!r} (design section 5 Gate 3); got {child.get('skeleton_law')!r}")
    c, cs = child.get("skeleton_law_coeffs"), src.get("skeleton_law_coeffs")
    if not isinstance(c, dict) or not isinstance(cs, dict) or sorted(c) != sorted(cs):
        raise ValueError(f"{cid}: skeleton_law_coeffs must hold the source's keys {sorted(cs or {})}; got {sorted(c) if isinstance(c, dict) else c!r}")
    other = sorted(k for k in c if k != "kappa" and c[k] != cs[k])
    if other:
        raise ValueError(f"{cid}: skeleton_law_coeffs differs from {src['child_id']}'s in {other}: only kappa (the packing stiffness) may differ in Gate 3; G = E1/2 and every other coefficient are the state's")
    if c.get("kappa") != kappa:
        raise ValueError(f"{cid}: arm {arm} has skeleton_law_coeffs.kappa {kappa!r} (the source's 0.98 for B0 B B2; {S46_KAPPA_ARM} for A and C); got {c.get('kappa')!r}")
    if child.get("restart_probe_steps") != steps:
        raise ValueError(f"{cid}: arm {arm} runs restart_probe_steps {steps} (design section 5 Gate 3); got {child.get('restart_probe_steps')!r}")
    if dt is None:
        if FIXED_DT_KEY in child:
            raise ValueError(f"{cid}: arm {arm} keeps the ORIGINAL adaptive controlDict (information only, design section 5 Gate 3 arm B0): {FIXED_DT_KEY} would fix its step")
    elif child.get(FIXED_DT_KEY) != dt:
        raise ValueError(f"{cid}: arm {arm} runs a fixed step {dt!r} s (48 us, design section 5 Gate 3); got {FIXED_DT_KEY} {child.get(FIXED_DT_KEY)!r}")
    if child.get(S46_PROBE_KEY) != S46_PROBE_FILE:
        raise ValueError(f"{cid}: every Gate 3 arm carries {S46_PROBE_KEY} {S46_PROBE_FILE!r} (the frozen 161-cell list, shipped as a case file); got {child.get(S46_PROBE_KEY)!r}")
    if child.get("movie_extra_fields") != src.get("movie_extra_fields"):
        raise ValueError(f"{cid}: movie_extra_fields {child.get('movie_extra_fields')!r} must equal its source's {src.get('movie_extra_fields')!r}: a restart's movie set is its source's (restart_driver.py declares no movie difference for s46_arm)")
    if "end_time_s" not in child or child.get("stop_after_step") is None:
        raise ValueError(f"{cid}: an s46_arm child names its own end_time_s and stop_after_step (the run control of its launch)")


def s47_arm_refusal(child: dict, series: dict, src: dict) -> None:
    """The s47_arm kind (S47 design sections 5 and 6): a restart of W86_M22's write 1034 that names its arm (s47_arm G0 GA GB GC GD GX AB0 AB1 AB2 AB3) and carries exactly that arm's row of S47_ARM_ROWS: the steps, the DECLARED number of
    phase passes (GB at 2 and GA at 1 are refused: a declaration that names the binary's other form would be silently inert, or would run the old binary on a dictionary it never ran), the solver library, the solver threads, the steps
    of the matrix switch and the cell-set file. The law and every coefficient are the source's (no arm changes the physics). The diff against the source in every other key is restart_probe_refusal's."""
    cid = child["child_id"]
    if (child["restart_source_child"], child["restart_source_index"]) != S47_ARM_SOURCE:
        raise ValueError(f"{cid}: an s47_arm child restarts {S47_ARM_SOURCE[0]}'s write at uniform/time index {S47_ARM_SOURCE[1]} (t 0.0242 s, run 20261202-215401); got {child['restart_source_child']!r} / {child['restart_source_index']!r}")
    if child.get(STATE_RELEASE_KEY) != S46_ARM_RELEASE:
        raise ValueError(f"{cid}: an s47_arm child must declare {STATE_RELEASE_KEY} {S46_ARM_RELEASE!r} (the source's log carries the S34 markers), got {child.get(STATE_RELEASE_KEY)!r}")
    arm = child.get(S47_ARM_KEY)
    if arm not in S47_ARM_ROWS:
        raise ValueError(f"{cid}: {S47_ARM_KEY} {arm!r} must be one of {sorted(S47_ARM_ROWS)} (the arms of BATCH 107 and 108)")
    steps, passes, library, threads, dump, probe_file = S47_ARM_ROWS[arm]
    if child.get("restart_probe_steps") != steps:
        raise ValueError(f"{cid}: arm {arm} runs restart_probe_steps {steps} (S47 design section 5); got {child.get('restart_probe_steps')!r}")
    n = child.get(S47_PASSES_KEY)
    if type(n) is not int or n != passes:
        raise ValueError(f"{cid}: arm {arm} declares {S47_PASSES_KEY} {passes} (S47 design section 6: GA, GC, GX and G0 carry the source's 2 passes, GB, GD and the AB arms the shipped 1); got {n!r}. A declaration the arm's binary does not run would be silently inert, "
                         f"or would run the old binary on a dictionary it never ran")
    if child.get("solver_library") != library:
        raise ValueError(f"{cid}: arm {arm} runs solver_library {library!r} (S47 design section 6: GA and GC release 8296be69 = s46, G0 release e8ed9d27 = s45, every other arm the S47 build); got {child.get('solver_library')!r}")
    if child.get("block_solver_threads") != threads:
        raise ValueError(f"{cid}: arm {arm} runs block_solver_threads {threads!r} (None = the key absent: MKL_NUM_THREADS decides; S47 design section 2.5); got {child.get('block_solver_threads')!r}")
    if child.get(S47_DUMP_KEY) != (list(dump) if dump else None):
        raise ValueError(f"{cid}: arm {arm} names {S47_DUMP_KEY} {list(dump) if dump else None!r} (the steps at which the runner creates writeLinearSystem; only AB0 writes the system); got {child.get(S47_DUMP_KEY)!r}")
    if dump and not all(type(k) is int and child["restart_source_index"] < k <= child["stop_after_step"] for k in dump):
        raise ValueError(f"{cid}: {S47_DUMP_KEY} {list(dump)} must lie inside the arm's steps ({child['restart_source_index']}, {child['stop_after_step']}]")
    if child.get("skeleton_law") != src.get("skeleton_law") or child.get("skeleton_law_coeffs") != src.get("skeleton_law_coeffs"):
        raise ValueError(f"{cid}: an s47_arm child carries its source's skeleton_law and skeleton_law_coeffs (no arm changes the physics); got {child.get('skeleton_law')!r} / {child.get('skeleton_law_coeffs')!r}")
    if child.get(FIXED_DT_KEY) != S46_FIXED_DT_S:
        raise ValueError(f"{cid}: every s47_arm child runs the fixed step {S46_FIXED_DT_S!r} s (48 us); got {FIXED_DT_KEY} {child.get(FIXED_DT_KEY)!r}")
    want_file = S46_PROBE_FILE if probe_file else None
    if child.get(S46_PROBE_KEY) != want_file:
        raise ValueError(f"{cid}: arm {arm} carries {S46_PROBE_KEY} {want_file!r} (G0 none: release e8ed9d27 reads no such entry, S47 design section 5); got {child.get(S46_PROBE_KEY)!r}")
    if child.get("movie_extra_fields") != src.get("movie_extra_fields"):
        raise ValueError(f"{cid}: movie_extra_fields {child.get('movie_extra_fields')!r} must equal its source's {src.get('movie_extra_fields')!r}: a restart's movie set is its source's")
    if "end_time_s" not in child or child.get("stop_after_step") is None:
        raise ValueError(f"{cid}: an s47_arm child names its own end_time_s and stop_after_step (the run control of its launch)")


def s47_write_passes(props: Path, child: dict) -> None:
    """The declared number of phase passes into phaseClotProperties (`nPhaseCorrectors N;`), only for a child that names n_phase_corrector_count; every other child has the template's (S47: 1)."""
    if S47_PASSES_KEY in child:
        add_or_replace_entry(props, "nPhaseCorrectors", int(child[S47_PASSES_KEY]))


def s47_passes_readback(props: Path, child: dict) -> None:
    """On the WRITTEN dictionary: nPhaseCorrectors appears exactly once, and is the child's declared number when it names one, else the template's 1 (S47 design section 2.3)."""
    got = re.findall(r"(?m)^\s*nPhaseCorrectors\s+([^;\s]+)\s*;", re.sub(r"//[^\n]*", "", props.read_text()))
    want = [str(child.get(S47_PASSES_KEY, 1))]
    if got != want:
        raise ValueError(f"{child['child_id']}: nPhaseCorrectors written as {got!r}, expected {want!r} (S47 design section 2.3)")


def s47_arm_stray_refusal(child: dict) -> None:
    """The s47_arm keys are read only by an s47_arm child (restart_driver.py's declared differences, the runner's request thread, the S47 readers): anywhere else they would be silently inert."""
    if child.get(RESTART_KIND_KEY) in (S47_ARM_KIND, S48_ARM_KIND):
        return          # an s48_arm child declares the phase passes too (s48_arm_refusal holds its row); the other two keys are refused there
    stray = [k for k in (S47_ARM_KEY, S47_PASSES_KEY, S47_DUMP_KEY) if k in child and not (k == S47_PASSES_KEY and child.get(RESTART_KIND_KEY) == CONTINUATION_KIND)]      # BATCH 111: a continuation of a pre-S47 source declares the pass count (continuation_refusal holds its value and source)
    if stray:
        raise ValueError(f"{child['child_id']}: {', '.join(stray)} is read only by a restart_kind {S47_ARM_KIND} child (the S47 arms); here it would be silently inert")


def s48_arm_refusal(child: dict, series: dict, src: dict) -> None:
    """The s48_arm kind (S46 stage 2 cost gate, design 2026-12-06-S46-stage2-fibre-network-production.md section 10.1): a restart of W86_M22's write 1034 that names its arm (s48_arm B1 AP B2 A0 B0P) and carries exactly that arm's row of S48_ARM_ROWS: the law, the
    packing stiffness kappa (the ONLY coefficient that may differ from the source's), the steps and the solver library; ONE declared phase pass in every arm; the fixed 48 us step; NO cell-set file (the Gate 3 probe is off in every arm), no solver-thread or matrix-dump key.
    The diff against the source in every other key is restart_probe_refusal's."""
    cid = child["child_id"]
    if (child["restart_source_child"], child["restart_source_index"]) != S48_ARM_SOURCE:
        raise ValueError(f"{cid}: an s48_arm child restarts {S48_ARM_SOURCE[0]}'s write at uniform/time index {S48_ARM_SOURCE[1]} (t 0.0242 s, run 20261202-215401); got {child['restart_source_child']!r} / {child['restart_source_index']!r}")
    if child.get(STATE_RELEASE_KEY) != S46_ARM_RELEASE:
        raise ValueError(f"{cid}: an s48_arm child must declare {STATE_RELEASE_KEY} {S46_ARM_RELEASE!r} (the source's log carries the S34 markers), got {child.get(STATE_RELEASE_KEY)!r}")
    arm = child.get(S48_ARM_KEY)
    if arm not in S48_ARM_ROWS:
        raise ValueError(f"{cid}: {S48_ARM_KEY} {arm!r} must be one of {sorted(S48_ARM_ROWS)} (the arms of BATCH 109 launch 1)")
    law, kappa, steps, library = S48_ARM_ROWS[arm]
    if child.get("skeleton_law") != law:
        raise ValueError(f"{cid}: arm {arm} runs skeleton_law {law!r} (design section 10.1: B1 B2 B0' today's law, A' and A0 the fibre-network law); got {child.get('skeleton_law')!r}")
    c, cs = child.get("skeleton_law_coeffs"), src.get("skeleton_law_coeffs")
    if not isinstance(c, dict) or not isinstance(cs, dict) or sorted(c) != sorted(cs):
        raise ValueError(f"{cid}: skeleton_law_coeffs must hold the source's keys {sorted(cs or {})}; got {sorted(c) if isinstance(c, dict) else c!r}")
    other = sorted(k for k in c if k != "kappa" and c[k] != cs[k])
    if other:
        raise ValueError(f"{cid}: skeleton_law_coeffs differs from {src['child_id']}'s in {other}: only kappa (the packing stiffness) may differ in an s48_arm child; G = E1/2 and every other coefficient are the state's")
    if c.get("kappa") != kappa:
        raise ValueError(f"{cid}: arm {arm} has skeleton_law_coeffs.kappa {kappa!r} (the source's 0.98 for B1 B2 B0P; {S46_KAPPA_ARM} for AP and A0, the S46 Gate 3 arm A's); got {c.get('kappa')!r}")
    if child.get("restart_probe_steps") != steps:
        raise ValueError(f"{cid}: arm {arm} runs restart_probe_steps {steps} (design section 10.1: 40 steps, A0 10); got {child.get('restart_probe_steps')!r}")
    n = child.get(S47_PASSES_KEY)
    if type(n) is not int or n != S48_PASSES:
        raise ValueError(f"{cid}: arm {arm} declares {S47_PASSES_KEY} {S48_PASSES} (the stage-2 build and release 34e5121e run ONE phase pass; the source's 2 is the declared difference); got {n!r}. A declaration the arm's binary does not run would be silently inert, "
                         f"or would run the binary on a dictionary it never ran")
    if child.get("solver_library") != library:
        raise ValueError(f"{cid}: arm {arm} runs solver_library {library!r} (design section 10.1: A0 and B0' release 34e5121e = s47, every other arm the stage-2 build); got {child.get('solver_library')!r}")
    for key in (S46_PROBE_KEY, "block_solver_threads", S47_DUMP_KEY, S47_ARM_KEY):
        if key in child:
            raise ValueError(f"{cid}: an s48_arm child carries no {key} (design section 10.1: the Gate 3 probe is OFF in every arm; one core, no matrix dump); here it would run a different measurement")
    if child.get(FIXED_DT_KEY) != S46_FIXED_DT_S:
        raise ValueError(f"{cid}: every s48_arm child runs the fixed step {S46_FIXED_DT_S!r} s (48 us); got {FIXED_DT_KEY} {child.get(FIXED_DT_KEY)!r}")
    if child.get("movie_extra_fields") != src.get("movie_extra_fields"):
        raise ValueError(f"{cid}: movie_extra_fields {child.get('movie_extra_fields')!r} must equal its source's {src.get('movie_extra_fields')!r}: a restart's movie set is its source's")
    if "end_time_s" not in child or child.get("stop_after_step") is None:
        raise ValueError(f"{cid}: an s48_arm child names its own end_time_s and stop_after_step (the run control of its launch)")
    if (child.get(TEAR_MEASURE_KEY) == "total") != (arm == "AT") or (TEAR_MEASURE_KEY in child and arm != "AT"):
        raise ValueError(f"{cid}: arm {arm}: {TEAR_MEASURE_KEY} is carried by arm AT alone, as `total` (design 4.3: A' (AP) and A0 carry no key, so C0 would catch a flipped default at run time; B1 B2 B0' run today's law, which refuses `total`); got {child.get(TEAR_MEASURE_KEY)!r}")


TEAR_MEASURE_KEY = "tear_stretch_measure"
TEAR_MEASURES = ("isochoric", "total")      # the solver's own words (phaseClotProperties tearStretchMeasure; solver report 09 "Fix round: total"): the default `isochoric` is an ABSENT key


def s48_tear_measure_refusal(child: dict) -> None:
    """tear_stretch_measure (S46 stage 2 design 4.3, decision D6): the key's words, the law it needs and the builds that read it. The solver refuses both a word other than isochoric|total and `total` with a skeletonLaw other than fibreNetwork
    (a FatalError that names the key); the generator refuses the same two here, and a key on a child whose solver_library names an older release (s45 s46 s47 ...: those builds never read it, so the key would be silently inert)."""
    if TEAR_MEASURE_KEY not in child:
        return
    cid, word = child["child_id"], child[TEAR_MEASURE_KEY]
    if not isinstance(word, str) or word not in TEAR_MEASURES:
        raise ValueError(f"{cid}: {TEAR_MEASURE_KEY} {word!r} must be one of {', '.join(TEAR_MEASURES)} (design S46 stage 2 4.3; the solver refuses any other word)")
    if word == "total" and child.get("skeleton_law") != S25_FN:
        raise ValueError(f"{cid}: tearStretchMeasure total requires skeletonLaw {S25_FN} (design S46 stage 2 4.3; D6); got skeleton_law {child.get('skeleton_law')!r}")
    if child.get("solver_library") is not None:
        raise ValueError(f"{cid}: {TEAR_MEASURE_KEY} on solver_library {child['solver_library']!r}: that release predates the key and never reads it, so it would be silently inert (design 4.3)")


# the Gate 4 cards (design 2026-12-06-S46-stage2-fibre-network-production.md 10.1 and 10.2): S48_G4P is S48_G4S with the first deltaT perturbed by 1e-9; S48_AR is S48_G4S stopped after ONE step. child -> (parent, the keys it may differ in, besides the underscore notes)
S48_CARD_PAIRS = {"S48_G4P": ("S48_G4S", {"child_id", "role", "expectation", "delta_t_s"}),
                  "S48_AR": ("S48_G4S", {"child_id", "role", "expectation", "stop_after_step", "wall_budget_h", "end_time_s", "write_interval_s", "write_schedule", "price_basis"})}
S48_G4P_DT_FACTOR = 1.0 - 1e-9      # the design says x (1 + 1e-9); the generator's delta_t_s ceiling (the series' 5e-06) forbids the upward form, so the same-size perturbation is taken downward (recorded in S48_G4P's _every_number_and_its_source)


def s48_card_pair_check(children: dict) -> None:
    """S48_G4P and S48_AR carry S48_G4S's card but for the keys of S48_CARD_PAIRS (a differing G0, kappa, permeability or measure would test another clot than the arm it is the noise floor / first-step check of); G4P's delta_t_s is exactly the series' step x S48_G4P_DT_FACTOR."""
    for cid, (parent, free) in S48_CARD_PAIRS.items():
        if cid not in children or parent not in children:
            continue
        a, b = children[cid], children[parent]
        diff = sorted(k for k in set(a) | set(b) if not k.startswith("_") and k not in free and a.get(k) != b.get(k))
        if diff:
            raise ValueError(f"{cid}: differs from {parent} in {diff}: it is {parent}'s card but for {sorted(free - {'child_id', 'role', 'expectation'})} (design 10.1 / 10.2)")
    if "S48_G4P" in children and "S48_G4S" in children:
        base = children["S48_G4S"].get("delta_t_s", 5e-06)
        if children["S48_G4P"].get("delta_t_s") != base * S48_G4P_DT_FACTOR:
            raise ValueError(f"S48_G4P: delta_t_s {children['S48_G4P'].get('delta_t_s')!r} must be S48_G4S's {base!r} x {S48_G4P_DT_FACTOR!r} (the first deltaT perturbed by 1e-9)")


def s48_write_tear_measure(props: Path, child: dict) -> None:
    """`tearStretchMeasure <word>;` into phaseClotProperties, ONLY for a child that names the key (every other dictionary is byte-identical), then read back from the written file."""
    if TEAR_MEASURE_KEY not in child:
        return
    add_or_replace_entry(props, "tearStretchMeasure", child[TEAR_MEASURE_KEY])
    text = re.sub(r"//[^\n]*", "", props.read_text())
    got = re.findall(r"(?m)^\s*tearStretchMeasure\s+([^;{}\s]+)\s*;", text)
    if got != [child[TEAR_MEASURE_KEY]]:
        raise ValueError(f"{child['child_id']}: tearStretchMeasure written as {got!r}, the child names {child[TEAR_MEASURE_KEY]!r}")


# S50 (design research/designs/2026-12-15-S50-intact-flank-layer.md rev. 2.2 sections 5 and 8; OI-160 D10): the tear-layer width w of form G, in SIMULATION (run) units, metres
# (0.42e-6 for D10's w = 21.6 um physical, a stated assumption). A model OPTION with no default: a child that names it gets `tearLayerWidth <w>;` in phaseClotProperties, every other dictionary is
# byte-identical. The solver refuses w not finite or <= 0, the key with tearIndicatorMin, with tearStretchMeasure total, on a mesh without one empty front/back pair, and h_P >= (thr/d_p) w (rule (iii));
# the generator refuses the same where it can see them, and the key where it would be silently inert. It cannot see h_P (cell areas exist only after blockMesh): that refusal is the solver's alone.
TEAR_LAYER_KEY = "tear_layer_width_m"


def s50_tear_layer_refusal(child: dict) -> None:
    """tear_layer_width_m (S50 section 8): a finite float > 0; never with tear_indicator_min or tear_stretch_measure total (the solver's own refusals, in its words); only on a clot (lt) child of
    the planar Y series (a gate or steady child has no tear, and the wedge series has no clot child: silently inert there); never with solver_library (an older release never reads it)."""
    if TEAR_LAYER_KEY not in child:
        return
    cid, w = child["child_id"], child[TEAR_LAYER_KEY]
    if type(w) is not float or not math.isfinite(w) or not w > 0:
        raise ValueError(f"{cid}: {TEAR_LAYER_KEY} {w!r} must be a finite float > 0 (w in simulation metres, no default; design S50 section 8: the solver refuses it otherwise)")
    if "tear_indicator_min" in child:
        raise ValueError(f"{cid}: {TEAR_LAYER_KEY} with tear_indicator_min is refused: the late-slide gate blocks the tear the layer rule converts (design S50 section 8)")
    if child.get(TEAR_MEASURE_KEY) == "total":
        raise ValueError(f"{cid}: {TEAR_LAYER_KEY} with tear_stretch_measure total is refused: at be = I the measure cbrt(phi0/a) can still exceed lc, a per-step re-fire (design S50 section 8)")
    if child.get("series") not in Y_MM_SERIES or child.get("mm_role") != "lt":
        raise ValueError(f"{cid}: {TEAR_LAYER_KEY} is read only on a clot (lt) child of the planar series {', '.join(Y_MM_SERIES)}: a gate or steady child has no tear and a wedge series no empty front/back pair (design S50 section 8); here it would be silently inert or refused")
    if child.get("solver_library") is not None:
        raise ValueError(f"{cid}: {TEAR_LAYER_KEY} on solver_library {child['solver_library']!r}: that release predates the key and never reads it, so it would be silently inert (design S50)")


def s50_write_tear_layer(props: Path, child: dict) -> None:
    """`tearLayerWidth <w>;` into phaseClotProperties ONLY for a child that names tear_layer_width_m, then read back from the written file (exactly once with the child's value; none otherwise)."""
    if TEAR_LAYER_KEY in child:
        add_or_replace_entry(props, "tearLayerWidth", repr(float(child[TEAR_LAYER_KEY])))
    text = re.sub(r"//[^\n]*", "", props.read_text())
    got = re.findall(r"(?m)^\s*tearLayerWidth\s+([^;\s]+)\s*;", text)
    want = [float(child[TEAR_LAYER_KEY])] if TEAR_LAYER_KEY in child else []
    if [float(g) for g in got] != want or len(re.findall(r"\btearLayerWidth\b", text)) != len(want):
        raise ValueError(f"{child['child_id']}: tearLayerWidth written as {got!r}, expected {want!r} (design S50 section 5)")


def s48_arm_stray_refusal(child: dict) -> None:
    """The s48_arm key is read only by an s48_arm child (restart_driver.py's declared differences, the runner's library, the BATCH 109 readers): anywhere else it would be silently inert."""
    if child.get(RESTART_KIND_KEY) != S48_ARM_KIND and S48_ARM_KEY in child:
        raise ValueError(f"{child['child_id']}: {S48_ARM_KEY} is read only by a restart_kind {S48_ARM_KIND} child (the arms of BATCH 109 launch 1); here it would be silently inert")


def s46_write_probe(case: Path, props: Path, child: dict, series: dict) -> None:
    """The Gate 3 cell-set list as a case file, only for a child that names cell_set_probe_file: the main case's constant/s46Gate3Cells.txt (its header `# nCells N` must be THIS series' mesh count, which the solver
    refuses otherwise) is copied into the child's constant/, and phaseClotProperties gets `cellSetProbeFile "constant/s46Gate3Cells.txt";` (quoted: a bare word may not hold a slash), resolved by the solver against the case directory."""
    if S46_PROBE_KEY not in child:
        return
    src = CASE / "constant" / S46_PROBE_SOURCE
    if not src.is_file():
        raise ValueError(f"{child['child_id']}: {S46_PROBE_KEY} needs {src} (the frozen Gate 3 list); it is absent")
    want = series["y_gate"]["mesh"]["counts"]["nCells"]
    heads = re.findall(r"(?m)^#\s*nCells\s+(\d+)\s*$", src.read_text())
    if heads != [str(want)]:
        raise ValueError(f"{child['child_id']}: {src.name} holds the header(s) `# nCells` {heads!r}, the series' mesh has {want} cells: the solver refuses a list for another mesh")
    bad = [ln for ln in src.read_text().splitlines() if ln.strip() and not ln.lstrip().startswith("#") and not (ln.split()[0].isdigit() and int(ln.split()[0]) < want)]
    if bad:
        raise ValueError(f"{child['child_id']}: {src.name} lists {len(bad)} cell(s) out of range [0, {want}) (first: {bad[0].strip()!r}): the solver refuses an index outside the mesh")
    shutil.copyfile(src, case / "constant" / S46_PROBE_SOURCE)
    add_or_replace_entry(props, "cellSetProbeFile", f'"{child[S46_PROBE_KEY]}"')


def s46_probe_readback(case: Path, props: Path, child: dict) -> None:
    """On the WRITTEN dictionary and tree: cellSetProbeFile appears exactly once with the child's path when it names the key, and not at all otherwise; the file is in the case, byte-equal to the source list."""
    text = re.sub(r"//[^\n]*", "", props.read_text())
    got = re.findall(r'(?m)^\s*cellSetProbeFile\s+"([^";]*)"\s*;', text)
    want = [child[S46_PROBE_KEY]] if S46_PROBE_KEY in child else []
    if got != want or len(re.findall(r"\bcellSetProbeFile\b", text)) != len(want):
        raise ValueError(f"{child['child_id']}: cellSetProbeFile written as {got!r}, expected {want!r} (S46 design section 9 G10)")
    if want:
        f = case / want[0]
        if not f.is_file() or f.read_bytes() != (CASE / "constant" / S46_PROBE_SOURCE).read_bytes():
            raise ValueError(f"{child['child_id']}: {want[0]} is absent from the case or differs from the main case's {S46_PROBE_SOURCE}")


def s46_arm_stray_refusal(child: dict) -> None:
    """The s46_arm keys are read only by an s46_arm child (the solver entry cellSetProbeFile, restart_driver.py's declared differences, assess_case's Gate 3 reader): anywhere else they would be silently inert."""
    if child.get(RESTART_KIND_KEY) == S46_ARM_KIND:
        return
    stray = [k for k in (S46_PROBE_KEY, S46_ARM_KEY) if k in child and not (k == S46_PROBE_KEY and child.get(RESTART_KIND_KEY) == S47_ARM_KIND)]      # the s47_arm kind reads cell_set_probe_file too (s47_arm_refusal holds its row)
    if stray:
        raise ValueError(f"{child['child_id']}: {', '.join(stray)} is read only by a restart_kind {S46_ARM_KIND} child (the Gate 3 arms of S46); here it would be silently inert")


def probe_arm_refusal(child: dict, series: dict, src: dict) -> None:
    """The probe_arm kind (design 2026-11-24-probe-late-slide.md rev. 1a; BATCH 96), refusals 1-7 of section 8: a restart of MCA_TT_S36_R18's write 1370 (PROBE_ARM_SOURCE) that declares restart_state_release "s34";
    at most ONE arm key differs from the source (tau_v_s exactly PROBE_ARM_TAU_FACTOR x the source's, tear_indicator_min exactly PROBE_ARM_TEAR_VALUE, solver_library s36 and never with the tear key); movie_extra_fields a
    non-empty list of distinct priced solver fields that the series' movie set does not already write; every other physics key equal to the source's is restart_probe_refusal's own diff, and the wall backstop cap is the kind's."""
    cid = child["child_id"]
    if (child["restart_source_child"], child["restart_source_index"]) != PROBE_ARM_SOURCE:
        raise ValueError(f"{cid}: a probe_arm child restarts {PROBE_ARM_SOURCE[0]}'s write at uniform/time index {PROBE_ARM_SOURCE[1]} (D's t 0.0242 s); got {child['restart_source_child']!r} / {child['restart_source_index']!r}")
    if child.get(STATE_RELEASE_KEY) != PROBE_ARM_RELEASE:
        raise ValueError(f"{cid}: a probe_arm child must declare {STATE_RELEASE_KEY} {PROBE_ARM_RELEASE!r} (D's log carries the S34 markers; restart_driver.py then requires them), got {child.get(STATE_RELEASE_KEY)!r}")
    if "end_time_s" not in child or child.get("stop_after_step") is None:
        raise ValueError(f"{cid}: a probe_arm child names its own end_time_s and stop_after_step (the run control of its launch)")
    if child.get("tear_indicator_min", _MISSING) is not _MISSING:
        v = child["tear_indicator_min"]
        if isinstance(v, bool) or not _is_number(v) or not math.isfinite(v) or v != PROBE_ARM_TEAR_VALUE:
            raise ValueError(f"{cid}: tear_indicator_min {v!r} must be exactly {PROBE_ARM_TEAR_VALUE!r} (the solver's own fringe/bulk split; the solver refuses any other value, and so does this generator)")
    # solver_library other than ADAPTIVE_DT_LIBRARIES ("s36", BATCH 95's pinned reference library) is refused earlier, by y_wide_child_refusal (a wide child's solver_library): nothing is repeated here.
    if "solver_library" in child and "tear_indicator_min" in child:
        raise ValueError(f"{cid}: solver_library s36 together with tear_indicator_min: the s36 library (ee3551ab) has no reader for the key, so it would be a silent no-op")
    tau_arm = "tau_v_s" in child and child["tau_v_s"] != src.get("tau_v_s")
    if tau_arm and not (_is_number(child["tau_v_s"]) and _is_number(src.get("tau_v_s")) and math.isclose(child["tau_v_s"], PROBE_ARM_TAU_FACTOR * src["tau_v_s"], rel_tol=1e-12)):
        raise ValueError(f"{cid}: tau_v_s {child['tau_v_s']!r} must be exactly {PROBE_ARM_TAU_FACTOR:g} x its source's {src.get('tau_v_s')!r} (the KV rate control B_TV2, design section 1)")
    arms = [k for k, on in (("tau_v_s", tau_arm), ("tear_indicator_min", "tear_indicator_min" in child), ("solver_library", "solver_library" in child)) if on]
    if len(arms) > 1:
        raise ValueError(f"{cid}: names more than one arm key ({', '.join(arms)}); a probe_arm child differs from its source in ONE (the probe has one variable per child)")
    movie_extra_list_refusal(child, series)


def movie_extra_list_refusal(child: dict, series: dict) -> None:
    """movie_extra_fields is a non-empty list of distinct solver fields the series' movie set does not already write, each with a measured size (PROBE_ARM_EXTRA_FIELDS): shared by the probe_arm kind and the cold-start child."""
    cid = child["child_id"]
    extra = child.get("movie_extra_fields", _MISSING)
    movie = series["y_gate"]["wide"]["write_sets"]["movie"]
    if (not isinstance(extra, list) or not extra or len(set(map(str, extra))) != len(extra) or any(not isinstance(f, str) for f in extra)
            or any(f not in WIDE_SOLVER_FIELDS or f in movie or f not in PROBE_ARM_EXTRA_FIELDS for f in extra)):
        raise ValueError(f"{cid}: movie_extra_fields {None if extra is _MISSING else extra!r} must be a non-empty list of distinct field names the solver writes (WIDE_SOLVER_FIELDS), not in the series' movie set {movie} and priced "
                         f"({sorted(PROBE_ARM_EXTRA_FIELDS)}: only those have a measured size)")


def movie_extra_refusal(child: dict, series: dict) -> None:
    """S44 (BATCH 103, W86_FS: thetaNetRef in every movie frame, OI-158): movie_extra_fields on a child that is not a probe_arm child (that kind's own rules are probe_arm_refusal's). It is read by y_wide_function_objects
    for a COLD-START child of a wide series only: a restart child's movie set is its source's (restart_driver.py declares the probe_arm difference and no other), so a restart or continuation naming it is refused."""
    if "movie_extra_fields" not in child or child.get(RESTART_KIND_KEY) in (PROBE_ARM_KIND, S46_ARM_KIND, S47_ARM_KIND, S48_ARM_KIND, CONTINUATION_KIND, BC_CHANGE_KIND, TEAR_LAYER_RESTART_KIND) or CLOCK_STOP_KEY in child:      # a continuation (a clock-stop one since BATCH 105, any since BATCH 111: the six BATCH 111 continuations restart thetaNetRef sources) names it EQUAL to its source's: continuation_refusal holds that
        return
    cid = child["child_id"]
    if child["series"] not in Y_WIDE_SERIES:
        raise ValueError(f"{cid}: movie_extra_fields is read only by the wide series {', '.join(Y_WIDE_SERIES)} (y_wide_function_objects); here it would be silently inert")
    restart = [k for k in RESTART_PROBE_KEYS + (RESTART_KIND_KEY,) if k in child]
    if restart:
        raise ValueError(f"{cid}: movie_extra_fields with {', '.join(restart)}: a restart's movie set is its source's (only a restart_kind {PROBE_ARM_KIND} child declares the difference to restart_driver.py); name it on a cold-start child")
    movie_extra_list_refusal(child, series)


def probe_arm_extra_bytes(child: dict, cells: int, o: dict) -> tuple:
    """(upper, measured) bytes of the extra movie fields of ONE movie write, scaled to the mesh like the series' own movie sizes (cells / ref_cells); (0.0, 0.0) for a child without movie_extra_fields."""
    s = cells / o["ref_cells"]
    fields = child.get("movie_extra_fields", ())
    priced = lambda f: PROBE_ARM_EXTRA_FIELDS.get(f, (1, 0))       # an unpriced name is probe_arm_refusal's to refuse (it runs after the wide pricing); a placeholder prices it here
    return (sum(priced(f)[0] * PROBE_ARM_UPPER_BYTES_PER_COMPONENT_CELL * o["ref_cells"] for f in fields) * s, sum(priced(f)[1] for f in fields) * s)


def y_wide_write_set(ext: dict, child: dict, sname: str) -> list:
    """The fields of write set `sname` as THIS child writes them: the series' list, and for the movie set the child's movie_extra_fields (probe_arm) appended in order."""
    return list(ext["wide"]["write_sets"][sname]) + (list(child.get("movie_extra_fields", ())) if sname == "movie" else [])


def probe_arm_write_tear(props: Path, child: dict) -> None:
    """Write tearIndicatorMin ONLY for a child that names tear_indicator_min (every other dictionary is byte-identical)."""
    if "tear_indicator_min" in child:
        add_or_replace_entry(props, "tearIndicatorMin", repr(float(child["tear_indicator_min"])))


def probe_arm_tear_readback(props: Path, child: dict) -> None:
    """On the WRITTEN dictionary: tearIndicatorMin appears exactly once with the child's value when it names tear_indicator_min, and not at all otherwise."""
    text = re.sub(r"//[^\n]*", "", props.read_text())
    got = re.findall(r"(?m)^\s*tearIndicatorMin\s+([^;\s]+)\s*;", text)
    want = [float(child["tear_indicator_min"])] if "tear_indicator_min" in child else []
    if [float(g) for g in got] != want or len(re.findall(r"\btearIndicatorMin\b", text)) != len(want):
        raise ValueError(f"{child['child_id']}: tearIndicatorMin written as {got!r}, expected {want!r} (design 2026-11-24-probe-late-slide.md section 2).")


def restart_probe_refusal(child: dict, series: dict, by_id: dict) -> None:
    """Every way a restart probe's keys could be inert, partial, or not a probe of the child they name. Applied to EVERY child: the keys are refused where nothing would read them."""
    named = [k for k in RESTART_PROBE_KEYS if k in child]
    stray = [k for k in PROBE_ARM_ONLY_KEYS if k in child and child.get(RESTART_KIND_KEY) != PROBE_ARM_KIND]
    if stray:
        raise ValueError(f"{child['child_id']}: {', '.join(stray)} is read only by a restart_kind {PROBE_ARM_KIND} child (the measuring key and the extra movie fields of design 2026-11-24-probe-late-slide.md); here it would be silently inert")
    if CLOCK_STOP_KEY in child and child.get(RESTART_KIND_KEY) != CONTINUATION_KIND:
        raise ValueError(f"{child['child_id']}: {CLOCK_STOP_KEY} is read only by a restart_kind {CONTINUATION_KIND} child (restart_driver.py: it restarts the source's clock-stop write); here it would be silently inert")
    movie_extra_refusal(child, series)
    s46_arm_stray_refusal(child)
    s47_arm_stray_refusal(child)
    s48_arm_stray_refusal(child)
    s48_tear_measure_refusal(child)
    if REPEATS_KEY in child and not is_fixed_dt_reader(child):
        raise ValueError(f"{child['child_id']}: {REPEATS_KEY} is read only by a fixed_dt reading child (fixed_dt_refusal's twin rule and the scorer's pinned reference); here it would be silently inert")
    if STATE_RELEASE_KEY in child and child.get(RESTART_KIND_KEY) not in ("fixed_dt", "adaptive_dt", PROBE_ARM_KIND, S46_ARM_KIND, S47_ARM_KIND, S48_ARM_KIND, BC_CHANGE_KIND, TEAR_LAYER_RESTART_KIND):
        raise ValueError(f"{child['child_id']}: {STATE_RELEASE_KEY} is read only by a fixed_dt or adaptive_dt child that restarts from a fixed_dt warm-up's write, or by a probe_arm child (restart_driver.py s34_state_refusal); here it would be silently inert")
    # BATCH 113: resistance_arm is read by a bc_change child (required there) and by a clot-free GATE child of a fanPressure series from rest (arm design Rev 3 sec. 4 C1: the F arm's open flow, arm F only); nowhere else
    c1_gate = child.get("mm_role") == "gate" and child["series"] in Y_MM_SERIES and RESTART_KIND_KEY not in child and "restart_source_child" not in child
    if (RESISTANCE_ARM_KEY in child and child.get(RESTART_KIND_KEY) != BC_CHANGE_KIND and not c1_gate) or (child.get(RESTART_KIND_KEY) == BC_CHANGE_KIND and RESISTANCE_ARM_KEY not in child):
        raise ValueError(f"{child['child_id']}: {RESISTANCE_ARM_KEY} is read only by, and required by, a restart_kind {BC_CHANGE_KIND} child (restart_driver.py bc_change_compare), and read by a clot-free gate child of {', '.join(Y_MM_SERIES)}; here it would be silently inert or missing")
    if RESISTANCE_ARM_KEY in child and c1_gate and bc_change_arm(child, series, by_id) != "F":
        raise ValueError(f"{child['child_id']}: a clot-free gate child runs only the F arm (Rd1 = Rd2 = 2 R_in, inlet_R 0; arm design Rev 3 sec. 4 C1-C5); S0 and S0' are restart gates")
    if child.get(RESTART_KIND_KEY) == CONTINUATION_KIND:
        return continuation_refusal(child, series, by_id)
    if child.get(RESTART_KIND_KEY) == BC_CHANGE_KIND:
        return bc_change_refusal(child, series, by_id)
    if child.get(RESTART_KIND_KEY) == TEAR_LAYER_RESTART_KIND:
        return tear_layer_restart_refusal(child, series, by_id)
    if not named:
        if RESTART_KIND_KEY in child:
            raise ValueError(f"{child['child_id']}: {RESTART_KIND_KEY} is read only by a restart probe ({', '.join(RESTART_PROBE_KEYS)}); here it would be silently inert")
        return
    cid = child["child_id"]
    if RESTART_KIND_KEY in child and child[RESTART_KIND_KEY] not in RESTART_KINDS:
        raise ValueError(f"{cid}: restart_kind {child[RESTART_KIND_KEY]!r} must be one of {sorted(RESTART_KINDS)}")
    if child["series"] not in Y_WIDE_SERIES:
        raise ValueError(f"{cid}: {', '.join(named)} is read only by the wide series {', '.join(Y_WIDE_SERIES)} (restart_driver.py / the wide pricing); here it would be silently inert")
    if len(named) != len(RESTART_PROBE_KEYS):
        raise ValueError(f"{cid}: {', '.join(RESTART_PROBE_KEYS)} go together (got {', '.join(named)}; one alone is silently inert or leaves the stop step underived)")
    src_id, idx, steps, stop = child["restart_source_child"], child["restart_source_index"], child["restart_probe_steps"], child.get("stop_after_step")
    if not all(_plain_int(v) and v >= 1 for v in (idx, steps)) or not _plain_int(stop):
        raise ValueError(f"{cid}: restart_source_index {idx!r}, restart_probe_steps {steps!r} and stop_after_step {stop!r} must be integers >= 1")
    if steps < RESTART_PROBE_MIN_STEPS and child.get(RESTART_KIND_KEY) not in (S46_ARM_KIND, S47_ARM_KIND, S48_ARM_KIND):      # s46_arm: B0's 10 steps; s47_arm: 5 to 40 steps; s48_arm: 10 or 40 (the s4x_arm_refusal functions hold the rows)
        raise ValueError(f"{cid}: restart_probe_steps {steps} is below {RESTART_PROBE_MIN_STEPS}: the pass rule (R5') compares steps 2-10 with steps 41-50")
    if stop != idx + steps:
        raise ValueError(f"{cid}: stop_after_step {stop} is not restart_source_index {idx} + restart_probe_steps {steps} = {idx + steps}: the watcher counts the ABSOLUTE step index "
                         f"(a restart's first record is step {idx + 1}), so any other value runs a different number of steps")
    src = by_id.get(src_id)
    if src is None or src_id == cid or src.get("series") != child["series"]:
        raise ValueError(f"{cid}: restart_source_child {src_id!r} must be another child_id of the same series")
    # a fixed_dt READER restarts from a fixed_dt WARM-UP's returned write (index above the warm-up's own restart_source_index; NOT bounded by the warm-up's stop_after_step: it ran past it to a clock stop). The warm-up
    # itself must restart from a production child, so the chain is two links and no more.
    pair = child.get(RESTART_KIND_KEY) == "fixed_dt" and src.get(RESTART_KIND_KEY) == "fixed_dt" and "write_every_step" in child
    adaptive = child.get(RESTART_KIND_KEY) == "adaptive_dt" and src.get(RESTART_KIND_KEY) == "fixed_dt"      # S37 run 1: an adaptive-step restart of the same warm-up (adaptive_dt_refusal holds the rest)
    if pair or adaptive:
        if "write_every_step" in src or any(k not in src for k in RESTART_PROBE_KEYS) or by_id.get(src["restart_source_child"], {}).get(RESTART_KIND_KEY) is not None:
            raise ValueError(f"{cid}: its source {src_id} is not a fixed_dt WARM-UP (restart_kind fixed_dt, a restart probe of a production child, no write_every_step): a reader restarts from a warm-up's write, not from another reader")
    if adaptive and idx < src["restart_source_index"]:
        raise ValueError(f"{cid}: restart_source_index {idx} is below its warm-up {src_id}'s own restart_source_index {src['restart_source_index']}: the warm-up's directory holds no older write")
    if pair:
        if idx <= src["restart_source_index"]:
            raise ValueError(f"{cid}: restart_source_index {idx} must exceed its warm-up {src_id}'s own restart_source_index {src['restart_source_index']} (the copied start is not the warm-up's own run); it is NOT bounded by the "
                             f"warm-up's stop_after_step {src.get('stop_after_step')} (the warm-up ran past it to a clock stop)")
    elif not adaptive and ("stop_after_step" in src or any(k in src for k in RESTART_PROBE_KEYS) or (src.get("clot_override") or {}).get("shape") == "none"):
        raise ValueError(f"{cid}: restart_source_child {src_id} is itself a dry-run, gate or probe child; a probe restarts a production (clot) child's state")
    wall_max = restart_probe_wall_max_h(child)
    if _is_number(child.get("wall_budget_h")) and not 0 < child["wall_budget_h"] <= wall_max:
        raise ValueError(f"{cid}: a restart probe needs wall_budget_h in (0, {wall_max}] h (the backstop of a few steps; got {child['wall_budget_h']!r})")
    free = RESTART_PROBE_FREE | {RESTART_KIND_KEY}
    if RESTART_KIND_KEY in child:
        restart_kind_refusal(child, series, src)
        free = free | set(RESTART_KINDS[child[RESTART_KIND_KEY]]["keys"])
    elif any(k in child for k in ("max_co",)):
        raise ValueError(f"{cid}: max_co is read by a restart probe only under restart_kind (step_halved); a probe carries its source's physics unchanged")
    if pair:
        free = free | FIXED_DT_READER_FREE
    if adaptive:
        free = free | ADAPTIVE_DT_FREE
    if RESTART_KIND_KEY in src and not (pair or adaptive):
        raise ValueError(f"{cid}: restart_source_child {src_id} is itself a restart_kind child")
    diff = sorted(k for k in set(child) | set(src) if k not in free and not k.startswith("_") and child.get(k, _MISSING) != src.get(k, _MISSING))
    if diff:
        raise ValueError(f"{cid}: differs from its source {src_id} in {diff}; a restart probe carries the source's physics unchanged (it may differ only in {sorted(free - {'child_id'})} "
                         f"and underscore notes), or restart_driver.py would refuse the restart, or the probe would not test the source's state")


_MISSING = object()

# the keys a reading child may differ from its warm-up in: identity, prose, its run control and its write schedule, the kind's key, its price (measured on the warm-up's returned write), the probe keys (its source and
# index are its own) and the declaration of its state's release (restart_state_release "s34": FD_W's own state is S33's and carries none).
FIXED_DT_READER_FREE = {"child_id", "role", "expectation", "stop_after_step", "wall_budget_h", "price_basis", "restart_price", "child_cap_gib", FIXED_DT_KEY, STATE_RELEASE_KEY, "repeats_child"} | set(FIXED_DT_READER_OWN_KEYS) | set(RESTART_PROBE_KEYS)
# what an adaptive_dt child may differ from its warm-up in: identity, prose, run control, the probe keys, the state declaration, the kind's own keys (it carries no fixed_delta_t_s, restart_price or child_cap_gib) and the library.
ADAPTIVE_DT_FREE = {"child_id", "role", "expectation", "stop_after_step", "wall_budget_h", "price_basis", "restart_price", "child_cap_gib", FIXED_DT_KEY, STATE_RELEASE_KEY, "solver_library"} | set(RESTART_PROBE_KEYS)
FIXED_DT_PRICE_KEYS = ("full_bytes", "constant_bytes", "source")     # restart_price: what a fixed_dt child's output is priced on (a returned run's measured sizes)


def fixed_dt_refusal(child: dict, series: dict, by_id: dict) -> None:
    """The fixed_dt kind (design 2026-11-19-probe-held-clot-fixed-dt.md rev. 3, R3.5 rows 5-8). Every child naming it: a fixed_delta_t_s that is a finite number in (0, 1e-5]; ONE role, a tarball restart
    (restart_source_child, with restart_source_index / restart_probe_steps / stop_after_step held by restart_probe_refusal); restart_from_child and restart_index are REFUSED (the sibling-reader role of rev. 2 is deleted, not
    kept as dead code); a restart_price block (the measured sizes the output is priced on). The role follows the source: a WARM-UP restarts from a production child, writes ONE full set at its stop and carries neither
    write_every_step nor restart_state_release (its S33 state has no S34 markers); a READING child restarts from a fixed_dt warm-up's returned write, carries write_every_step true (a full write every step, purgeWrite
    10), restart_state_release "s34" (restart_driver then requires the markers), a restart_price measured on that returned run, and every other key equal to the warm-up's; no two readers of one warm-up at one step."""
    cid, dt = child["child_id"], child.get(FIXED_DT_KEY)
    _src0 = by_id.get(child.get("restart_source_child")) or {}
    cap = _src0.get("max_delta_t_s", series.get("max_delta_t_s"))
    if isinstance(dt, bool) or not _is_number(dt) or not math.isfinite(dt) or not _is_number(cap) or not 0 < dt <= cap:
        raise ValueError(f"{cid}: restart_kind fixed_dt needs {FIXED_DT_KEY} a finite number in (0, {cap!r}] s, the max_delta_t_s its source ran under (got {dt!r}): it is written as `deltaT` under `adjustTimeStep no`; "
                         f"a larger step was never taken from that state")
    sibling = [k for k in ("restart_from_child", "restart_index") if k in child]
    if sibling:
        raise ValueError(f"{cid}: {sibling} are refused under restart_kind fixed_dt: the sibling-reader role (a restart from a sibling's directory of the same session) is deleted; a fixed_dt child is ONE role, a tarball "
                         f"restart (restart_source_child, restart_source_index, restart_probe_steps)")
    if "restart_source_child" not in child:
        raise ValueError(f"{cid}: restart_kind fixed_dt is a restart probe (restart_source_child, restart_source_index, restart_probe_steps); without them the kind would be silently inert")
    if child["series"] not in Y_WIDE_SERIES:
        raise ValueError(f"{cid}: restart_kind fixed_dt is read only by the wide series {', '.join(Y_WIDE_SERIES)} (y_wide_price prices it); here it would be silently inert")
    rp = child.get("restart_price")
    if not isinstance(rp, dict) or sorted(k for k in rp if not k.startswith("_")) != sorted(FIXED_DT_PRICE_KEYS) \
            or not all(_plain_int(rp[k]) and rp[k] > 0 for k in ("full_bytes", "constant_bytes")) or not isinstance(rp["source"], str) or not rp["source"]:
        raise ValueError(f"{cid}: restart_price must hold exactly {list(FIXED_DT_PRICE_KEYS)} (positive integer bytes of one full write and of constant/, and the returned run they were measured on); got {rp!r}")
    src_id = child["restart_source_child"]
    src = by_id.get(src_id)
    if src is None or src_id == cid or src.get("series") != child["series"]:
        raise ValueError(f"{cid}: restart_source_child {src_id!r} must be another child_id of the same series")
    reading = "write_every_step" in child
    src_warm = src.get(RESTART_KIND_KEY) == "fixed_dt"
    if reading and not src_warm:
        raise ValueError(f"{cid}: write_every_step marks a fixed_dt READING child (its source a fixed_dt warm-up); its source {src_id} is a production child, so this is the warm-up, which writes ONE full set at its stop "
                         f"(a full write every step would also price and return a set per step)")
    if src_warm and not reading:
        raise ValueError(f"{cid}: a fixed_dt reading child (its source {src_id} is a fixed_dt warm-up) writes a full directory every step: write_every_step true (purgeWrite {S25_RT1_PURGE_WRITE} keeps the last {S25_RT1_PURGE_WRITE})")
    rel = child.get(STATE_RELEASE_KEY, _MISSING)
    if not reading:
        if rel is not _MISSING:
            raise ValueError(f"{cid}: {STATE_RELEASE_KEY} {rel!r} on a fixed_dt warm-up: its source state is a production child's (S33, no S34 markers) and keeps the fixed_dt exemption; declaring it would refuse the restart")
        lib = child.get("solver_library", _MISSING)
        if lib is not _MISSING and lib not in FIXED_DT_GATE_LIBRARIES:
            raise ValueError(f"{cid}: a fixed_dt warm-up may name solver_library only in {list(FIXED_DT_GATE_LIBRARIES)} (S41 Stage 0: today's solver, the pinned ce33af99 library); got {lib!r}")
        fixed_dt_end_refusal(child, src, dt)
        return
    # a reading child
    if rel != STATE_RELEASE_VALUES[0]:
        raise ValueError(f"{cid}: a fixed_dt reading child restarts from a state written by S34 and must declare {STATE_RELEASE_KEY} {STATE_RELEASE_VALUES[0]!r} (restart_driver.py then refuses a state without the S34 markers; "
                         f"the fixed_dt exemption does not apply to it); got {rel!r}")
    if child.get("write_every_step") is not True:
        raise ValueError(f"{cid}: a fixed_dt reading child writes a full directory every step (write_every_step true; purgeWrite {S25_RT1_PURGE_WRITE} keeps the last {S25_RT1_PURGE_WRITE}); got {child.get('write_every_step')!r}")
    steps, stop = child.get("restart_probe_steps"), child.get("stop_after_step")
    if not _plain_int(steps) or not _plain_int(stop) or steps < FIXED_DT_READER_MIN_STEPS:
        raise ValueError(f"{cid}: a fixed_dt reading child runs restart_probe_steps {steps!r} (stop_after_step {stop!r}); it needs integers, at least {FIXED_DT_READER_MIN_STEPS}: the matched-time windows "
                         f"(5e-8 steps 40-50 against 5e-7 steps 4-5) read record 50")
    wh = child.get("wall_budget_h")
    if isinstance(wh, bool) or not _is_number(wh) or not 0 < wh <= FIXED_DT_READER_WALL_MAX_H:
        raise ValueError(f"{cid}: a fixed_dt reading child needs wall_budget_h in (0, {FIXED_DT_READER_WALL_MAX_H}] h (the backstop; got {wh!r})")
    if "frame_interval_s" in child or "frame_fields" in child or "end_time_s" not in child:
        raise ValueError(f"{cid}: a fixed_dt reading child names its own end_time_s (the backstop) and carries no frame keys (a fixed step is never shortened to a frame time)")
    if "restart_source_child" not in src or src.get("write_every_step") is not None:
        raise ValueError(f"{cid}: its source {src_id} is not a fixed_dt warm-up (restart_kind fixed_dt with restart_source_child and no write_every_step): a reading child restarts from a warm-up's write, not from another reader")
    if rp == src.get("restart_price") or FIXED_DT_READER_PRICE_RUN not in rp["source"]:
        raise ValueError(f"{cid}: a reading child's restart_price is measured on the returned run of its warm-up's write (run {FIXED_DT_READER_PRICE_RUN}: FD_W's index-3948 write), not on the warm-up's own start state "
                         f"(MCA_NT's): its source string must name that run and its numbers differ from {src_id}'s; got {rp!r}")
    diff = sorted(k for k in set(child) | set(src) if k not in FIXED_DT_READER_FREE and not k.startswith("_") and child.get(k, _MISSING) != src.get(k, _MISSING))
    if diff:
        raise ValueError(f"{cid}: differs from its warm-up {src_id} in {diff}; a reading child carries the warm-up's physics unchanged (it may differ only in {sorted(FIXED_DT_READER_FREE - set(RESTART_PROBE_KEYS))} and underscore notes)")
    rep_of = child.get(REPEATS_KEY)
    if rep_of is not None:       # S37 run 1: a reader that REPEATS an earlier reader on the current build (the same state, the same step): the one declared exception to "no two readers at one step"
        ref = by_id.get(rep_of) if isinstance(rep_of, str) else None
        if ref is None or rep_of == cid or not is_fixed_dt_reader(ref) or ref.get("restart_source_child") != src_id or ref.get("restart_source_index") != child["restart_source_index"] or ref.get(FIXED_DT_KEY) != dt:
            raise ValueError(f"{cid}: {REPEATS_KEY} {rep_of!r} must name another fixed_dt reader of {src_id}'s write {child['restart_source_index']} at the same fixed_delta_t_s {dt!r} (the reading it repeats on this build)")
    twin = sorted(o["child_id"] for o in by_id.values() if o["child_id"] != cid and o.get("restart_source_child") == src_id and o.get("restart_source_index") == child["restart_source_index"] and o.get(FIXED_DT_KEY) == dt
                  and "write_every_step" in o and o["child_id"] != rep_of and o.get(REPEATS_KEY) != cid)
    if twin:
        raise ValueError(f"{cid}: {twin} also read {src_id}'s write {child['restart_source_index']} at fixed_delta_t_s {dt!r}: the readers of one warm-up differ in the step (the one variable), two at the same step are one reading twice")


def fixed_dt_end_refusal(child: dict, src: dict, dt: float) -> None:
    """S41 Stage 0 (BATCH 99): a fixed_dt warm-up runs restart_probe_steps steps of dt from a write at or before its source's end_time_s, so its endTime must lie past src_end + (steps + 1) dt (the step stop, a writeNow,
    comes first) and within one more dt (a later end is a horizon nothing reads). restart_driver.py masks endTime for the kind. The source's own end is the bound because the write's time is not in the controls."""
    cid, steps, et, se = child["child_id"], child.get("restart_probe_steps"), child.get("end_time_s"), src.get("end_time_s")
    if not (_plain_int(steps) and _is_number(et) and _is_number(se)):
        raise ValueError(f"{cid}: a fixed_dt warm-up names end_time_s and restart_probe_steps, and its source an end_time_s (got {et!r}, {steps!r}, {se!r})")
    lo, hi = se + (steps + 1) * dt, se + (steps + 2) * dt
    if not lo * (1 + 1e-12) <= et <= hi:
        raise ValueError(f"{cid}: end_time_s {et!r} must lie in [{lo!r}, {hi!r}] = source end {se!r} + ({steps} + 1 .. {steps} + 2) x {dt!r}: below it the run ends at endTime before the step stop (no stop write, fewer steps); "
                         f"above it the end is a horizon nothing reads")


# continuation (S41 Stage 1, W86_S41C; design 2026-11-27-S41-two-part-transient-bound.md rev. 2.1 sec. 7, CE ruling R5): a restart of ANOTHER child's last full write, the one at that child's endTime, run on to its own
# endTime. It is not a probe (no index, no step count: the source's step count at its end is not known before it runs). It differs from its source ONLY in the run control (end_time_s, write_interval_s, write_schedule,
# wall_budget_h) and its prose; restart_driver.py masks controlDict endTime, writeInterval and the movieSet*/beSet* windows (their objects stay equal) and refuses a chosen write that is not the source's last scheduled
# write. write_schedule is free because the source's frames end at the source's end, and the end rule (y_wide_child_refusal) refuses an end past the last movie mark (report 07b). S34 markers required (no exemption).
CONTINUATION_KIND = "continuation"
# BATCH 105, W86_CAX (design research/designs/2026-12-02-case-b105-w86-followups.md sec. 4 items 1, 2 and 7): `restart_source_clock_stop: true` is read ONLY by a continuation. The source stopped on the wall clock (OpenFOAM's stopAtClockTime
# writes, then stops), so its last write is at the stop, not at a scheduled time, and its horizon was never reached: the child finishes the SOURCE'S OWN horizon (end_time_s EQUAL to the source's), carries the source's movie set (movie_extra_fields EQUAL), and is
# priced from the stop write (price_basis.start_time_s). restart_driver.py accepts the stop write only on the source log's own evidence (the stopAtClockTime line, then the one step it wrote) and refuses it otherwise (exit 4).
CLOCK_STOP_KEY = "restart_source_clock_stop"
# BATCH 111 (design 2026-12-10 DESIGN sections 1-2, docket research/investigations/20261210-1008-he-three-outcomes/): the free keys of a continuation grow by four, each read: price_basis (a continuation prices its output from the write it restarts, price_basis.start_time_s, as the
# clock-stop continuation does; without start_time_s it is priced from t = 0 as before), child_cap_gib (the output cap of a run that extends its source by up to 3.5 times), n_phase_corrector_count (OI-181: the declared pass count, below) and restart_chain (item 2, below).
CHAIN_KEY = "restart_chain"
PRE_S47_SOURCES = ("W86_TK44", "W86_M22", "W86_CAX", "W86_BM", "W86_BM21")      # the sources whose returned runs hold nPhaseCorrectors 2 (builds 31a7c662, cc191c2c, cc191c2c, e8ed9d27, e8ed9d27: all before S47, release 5c9cb17e, which writes 1; research/investigations/20261210-1008-he-three-outcomes/51-restart-and-cost.md section 1, OI-181)
CONTINUATION_FREE = {"child_id", "role", "expectation", "end_time_s", "write_interval_s", "write_schedule", "wall_budget_h", RESTART_KIND_KEY, "restart_source_child", CLOCK_STOP_KEY, "price_basis", "child_cap_gib", S47_PASSES_KEY, CHAIN_KEY}      # "child_cap_gib" = WIDE_CHILD_CAP_KEY (defined below)


def continuation_refusal(child: dict, series: dict, by_id: dict) -> None:
    """The continuation kind: restart_source_child names another production child of the same series that is no restart of any kind and runs to its endTime (no stop_after_step), whose endTime lies within one
    max_delta_t_s after a whole number of its write_interval_s (so its last scheduled write IS at its end: OF-13 writes only at a write time or on writeNow, Time.C L1196-1255); this child ends later; no other restart key; every other key equal."""
    cid = child["child_id"]
    stray = [k for k in RESTART_PROBE_KEYS[1:] + ("stop_after_step", FIXED_DT_KEY, STATE_RELEASE_KEY, "restart_price", "restart_from_child", "restart_index", "write_every_step") if k in child]
    if stray:
        raise ValueError(f"{cid}: restart_kind {CONTINUATION_KIND} restarts the source's END write and runs to its own endTime; {stray} would be silently inert or would make it a probe")
    src_id = child.get("restart_source_child")
    src = by_id.get(src_id) if isinstance(src_id, str) else None
    if src is None or src_id == cid or src.get("series") != child["series"] or child["series"] not in Y_WIDE_SERIES:
        raise ValueError(f"{cid}: restart_source_child {src_id!r} must be another child_id of the same wide series")
    # BATCH 111 item 2 (R15): the source may itself be a continuation (W86_CAX, a continuation of W86_CA's clock stop), exactly one deep: the chain [root, source] is recorded in the child (restart_chain) and must be the one the controls hold.
    src_is_cont = src.get(RESTART_KIND_KEY) == CONTINUATION_KIND
    root = by_id.get(src.get("restart_source_child")) if src_is_cont else None
    if any(k in src for k in ("stop_after_step", "restart_from_child")) or (not src_is_cont and any(k in src for k in (RESTART_KIND_KEY, "restart_source_child"))) \
            or (src_is_cont and (root is None or root.get("series") != child["series"] or any(k in root for k in (RESTART_KIND_KEY, "restart_source_child", "stop_after_step", "restart_from_child")))):
        raise ValueError(f"{cid}: its source {src_id} is itself a restart (other than a continuation of a production child) or a step-stopped child; a continuation restarts a production child's end write, or the end write of a continuation of one (a chain of two)")
    chain = child.get(CHAIN_KEY, _MISSING)
    if src_is_cont and chain != [src["restart_source_child"], src_id]:
        raise ValueError(f"{cid}: its source {src_id} is a continuation of {src.get('restart_source_child')!r}: the child records the chain as {CHAIN_KEY} {[src.get('restart_source_child'), src_id]!r}; got {None if chain is _MISSING else chain!r}")
    if not src_is_cont and chain is not _MISSING:
        raise ValueError(f"{cid}: {CHAIN_KEY} is read only by a continuation of a continuation (BATCH 111, R15); its source {src_id} is a production child, so the key would be silently inert")
    se, sw, et = src.get("end_time_s"), src.get("write_interval_s", series.get("write_interval_s")), child.get("end_time_s")
    dtm = src.get("max_delta_t_s", series.get("max_delta_t_s"))
    k = math.floor(se / sw + 1e-9) if _is_number(se) and _is_number(sw) and sw > 0 else 0
    if not (_is_number(se) and _is_number(sw) and _is_number(et) and _is_number(dtm)) or k < 1 or not 0 <= se - k * sw <= dtm * (1 + 1e-9):
        raise ValueError(f"{cid}: its source {src_id}'s end_time_s {se!r} must lie within one max_delta_t_s {dtm!r} after a whole number of its write_interval_s {sw!r}: otherwise its last scheduled write is not at its end and there is nothing to continue")
    clock = child.get(CLOCK_STOP_KEY, _MISSING)
    if clock is not _MISSING:
        # BATCH 105 (W86_CAX): the source stopped on the wall clock before it reached its end, so the child finishes the SOURCE'S OWN horizon: end_time_s EQUAL to it (later would be another horizon, earlier nothing to run). Its movie set is its source's, so a
        # movie_extra_fields differing from the source's is refused in these words (without the key a continuation may name none: movie_extra_refusal); its price_basis carries start_time_s, the stop write the output is priced from, inside (0, the source's end).
        if clock is not True:
            raise ValueError(f"{cid}: {CLOCK_STOP_KEY} {clock!r} must be true (the key is read by presence; any other value would leave a child that looks like a clock-stop continuation and is not)")
        if not _is_number(et) or et != se:
            raise ValueError(f"{cid}: end_time_s {et!r} must EQUAL its source's {se!r} under {CLOCK_STOP_KEY}: the source's clock stop cut off that horizon and the continuation finishes it (a later end is another experiment)")
        if child.get("movie_extra_fields", _MISSING) != src.get("movie_extra_fields", _MISSING):
            raise ValueError(f"{cid}: movie_extra_fields {child.get('movie_extra_fields', _MISSING)!r} differs from its source {src_id}'s {src.get('movie_extra_fields', _MISSING)!r}: a clock-stop continuation writes its source's frames, so the movie set must be EQUAL (name the source's list, or neither)")
        if "movie_extra_fields" in child:
            movie_extra_list_refusal(child, series)
        t0 = (child.get("price_basis") or {}).get("start_time_s") if isinstance(child.get("price_basis"), dict) else None
        if not _is_number(t0) or not 0.0 < t0 < se:
            raise ValueError(f"{cid}: price_basis.start_time_s {t0!r} must be a number inside (0, the source's end {se!r}): the time of the source's clock-stop write, which the output is priced from (restart_driver.py refuses any other chosen write)")
    elif not et > se:
        raise ValueError(f"{cid}: end_time_s {et!r} must be later than its source's {se!r} (nothing to run)")
    else:
        # BATCH 111: a plain continuation may name price_basis.start_time_s, the write it restarts (the source's last scheduled write, k x its write_interval_s), and is then priced from it (y_wide_price)
        pb = child.get("price_basis")
        t0 = pb.get("start_time_s") if isinstance(pb, dict) else None
        if t0 is not None and (not _is_number(t0) or not math.isclose(float(t0), k * sw, rel_tol=1e-9, abs_tol=0.0)):
            raise ValueError(f"{cid}: price_basis.start_time_s {t0!r} must be the source's last scheduled write {k * sw!r} (k = {k} x its write_interval_s {sw!r}): the write the continuation restarts and is priced from")
    # BATCH 111 item 1 (OI-181): a continuation of a PRE-S47 source declares the pass count it runs (1; the source's returned dictionaries hold 2) as a stated difference, which restart_driver.py masks and ties to the written case
    if S47_PASSES_KEY in child:
        if child[S47_PASSES_KEY] != 1 or type(child[S47_PASSES_KEY]) is not int or src_id not in PRE_S47_SOURCES:
            raise ValueError(f"{cid}: {S47_PASSES_KEY} {child[S47_PASSES_KEY]!r} on a continuation of {src_id}: it is read only as the integer 1 and only for a source whose returned run holds 2 passes ({', '.join(PRE_S47_SOURCES)}); a source of the S47 build or later has nothing to declare and the key would be silently inert")
    # S41 probe W86_TC (design 2026-11-28-S41-rest-probe-W86_TC.md sec. 2): a continuation may run TODAY's solver on its source's state, i.e. name solver_library in GATE_LIBRARIES while its source runs the live build.
    # The key picks the binary (child.env), not the physics: no dictionary reads it. Any other library, or a source that names one itself, stays under the equality rule below.
    lib = child.get("solver_library", _MISSING)
    if lib is not _MISSING and (lib not in GATE_LIBRARIES or "solver_library" in src):
        raise ValueError(f"{cid}: a continuation may name solver_library only in {list(GATE_LIBRARIES)} and only when its source {src_id} names none (today's solver on the source's state); got {lib!r}, source {src.get('solver_library', 'none')!r}")
    free = CONTINUATION_FREE      # price_basis is free for every continuation (BATCH 111): a clock stop and a start_time_s price from the restart write (y_wide_price)
    diff = sorted(k for k in set(child) | set(src) if k not in free and (k != "solver_library" or lib is _MISSING) and not k.startswith("_") and child.get(k, _MISSING) != src.get(k, _MISSING))
    if diff:
        raise ValueError(f"{cid}: differs from its source {src_id} in {diff}; a continuation carries the source's physics unchanged (free: {sorted(free - {'child_id'})}, solver_library as above, and underscore notes)")


# BATCH 113 (design research/designs/2026-12-11-case-resistance-outlet-arm.md Rev 4 sec. 3; D5 of docket research/investigations/20261211-2100-batch111-returns): an INDEXED restart of another production child's full
# write (restart_source_index) whose one physics difference is its p boundary: the outlet's per-half distal resistance (codedFixedValue, restart_driver.resistance_outlet_entry) and the inlet fanCurve R, both from
# `resistance_arm` {Rd1, Rd2, inlet_R} (kinematic sim per m3/s). restart_driver.py compares the regenerated 0/ with the source's, allows exactly those two entries, and splices them into the copied write's p.
BC_CHANGE_KIND = "bc_change"
RESISTANCE_ARM_KEY = "resistance_arm"
# The arm table (Rev 3 sec. 1 rows S0, S0', F; Rev 4 drops U and L), in units of the source's inlet R_in (its fanCurve R): F moves R_in to the daughters at f = 1, R_d = 2 R_in per half, so R_d Q0 / 2 = R_in Q0 and the
# open Q0 is kept by construction (Rev 3 L15; exact 2 R_in, not the rounded 2.1412e10 of the prose); S0 is the seam twin (the reservoir with the coded outlet at R_d 0); S0' exercises F's inlet R = 0 path at R_d 0.
BC_CHANGE_ARMS = {"F": (2.0, 2.0, 0.0), "S0": (0.0, 0.0, 1.0), "S0P": (0.0, 0.0, 0.0)}
BC_CHANGE_GATE_ARMS = ("S0", "S0P")            # gates: a step-count stop (stop_after_step) is read only on these
BC_CHANGE_FREE = (CONTINUATION_FREE - {CLOCK_STOP_KEY, S47_PASSES_KEY, CHAIN_KEY}) | {"restart_source_index", STATE_RELEASE_KEY, RESISTANCE_ARM_KEY, "stop_after_step", "_what_a_failing_run_looks_like"}


def bc_change_arm(child: dict, series: dict, by_id: dict) -> str:
    """-> the arm name (BC_CHANGE_ARMS) the child's resistance_arm matches at rel 1e-12 against its source's inlet R_in; ValueError otherwise"""
    cid, arm = child["child_id"], child.get(RESISTANCE_ARM_KEY)
    if not isinstance(arm, dict) or set(arm) != {"Rd1", "Rd2", "inlet_R"} or any(not _is_number(v) or not math.isfinite(v) or v < 0 for v in arm.values()):
        raise ValueError(f"{cid}: {RESISTANCE_ARM_KEY} {arm!r} must be {{Rd1, Rd2, inlet_R}}, each a finite number >= 0 (kinematic sim per m3/s)")
    r_in = y_mm_child_drive(by_id[child["restart_source_child"]] if "restart_source_child" in child else child, series, y_mm_derived(series))["R_fan"]      # a C1 gate child: its own (the series') R_in
    for name, (k1, k2, ki) in BC_CHANGE_ARMS.items():
        if all(math.isclose(arm[k], f * r_in, rel_tol=1e-12, abs_tol=0.0) for k, f in (("Rd1", k1), ("Rd2", k2), ("inlet_R", ki))):
            return name
    raise ValueError(f"{cid}: {RESISTANCE_ARM_KEY} {arm!r} is none of the arm table {BC_CHANGE_ARMS} x the source's R_in {r_in!r} (rel 1e-12): an arm without a design row is another experiment")


def bc_change_refusal(child: dict, series: dict, by_id: dict) -> None:
    """restart_kind bc_change: restart_source_child names another production child of the same wide (fanPressure) series that is no restart of any kind; restart_source_index a plain int >= 1;
    restart_state_release "s34" (the source log carries the S34 markers); resistance_arm one of BC_CHANGE_ARMS; price_basis.start_time_s the time of that write, a whole number of the source's write_interval_s
    inside (0, its end]; end_time_s later; stop_after_step (an int past the index) only on a gate arm and REQUIRED there; every other key equal to the source's."""
    cid = child["child_id"]
    stray = [k for k in ("restart_probe_steps", FIXED_DT_KEY, "restart_price", "restart_from_child", "restart_index", "write_every_step", CLOCK_STOP_KEY, CHAIN_KEY, S47_PASSES_KEY) if k in child]
    if stray:
        raise ValueError(f"{cid}: restart_kind {BC_CHANGE_KIND} is an indexed restart that changes the p boundary only; {stray} would be silently inert or would make it another kind")
    src_id = child.get("restart_source_child")
    src = by_id.get(src_id) if isinstance(src_id, str) else None
    if src is None or src_id == cid or src.get("series") != child["series"] or child["series"] not in Y_MM_SERIES:
        raise ValueError(f"{cid}: restart_source_child {src_id!r} must be another child_id of the same fanPressure series ({', '.join(Y_MM_SERIES)})")
    if any(k in src for k in (RESTART_KIND_KEY, "restart_source_child", "stop_after_step", "restart_from_child", RESISTANCE_ARM_KEY)):
        raise ValueError(f"{cid}: its source {src_id} is itself a restart, a step-stopped child or an arm; a bc_change restarts a production child's write")
    idx = child.get("restart_source_index")
    if not _plain_int(idx) or idx < 1:
        raise ValueError(f"{cid}: restart_source_index {idx!r} must be a plain integer >= 1 (the uniform/time index of the source write; restart_driver.py refuses any other write)")
    if child.get(STATE_RELEASE_KEY) != "s34":
        raise ValueError(f"{cid}: {STATE_RELEASE_KEY} must be \"s34\" (the source session's log carries the S34 markers; restart_driver.s34_state_refusal requires them)")
    arm = bc_change_arm(child, series, by_id)
    se, sw, et = src.get("end_time_s"), src.get("write_interval_s", series.get("write_interval_s")), child.get("end_time_s")
    if arm in BC_CHANGE_GATE_ARMS:      # a gate is a dry-run child (its steps are stop_after_step; price_basis is refused there): priced from t = 0, an upper bound
        if "price_basis" in child:
            raise ValueError(f"{cid}: a gate arm ({arm}) is priced by its stop_after_step; price_basis would be silently inert")
        t0 = 0.0
    else:
        pb = child.get("price_basis")
        t0 = pb.get("start_time_s") if isinstance(pb, dict) else None
        k = round(t0 / sw) if _is_number(t0) and _is_number(sw) and sw > 0 else 0
        if not (_is_number(se) and k >= 1 and math.isclose(t0, k * sw, rel_tol=1e-9, abs_tol=0.0) and 0 < t0 <= se):
            raise ValueError(f"{cid}: price_basis.start_time_s {t0!r} must be a full write of the source (a whole number of its write_interval_s {sw!r} inside (0, its end {se!r}]): the write at restart_source_index {idx}")
    if not _is_number(et) or not et > t0:
        raise ValueError(f"{cid}: end_time_s {et!r} must be later than the restart write {t0!r} (nothing to run)")
    stop = child.get("stop_after_step", _MISSING)
    if (arm in BC_CHANGE_GATE_ARMS) != (stop is not _MISSING) or (stop is not _MISSING and (not _plain_int(stop) or stop <= idx)):
        raise ValueError(f"{cid}: stop_after_step {None if stop is _MISSING else stop!r}: a gate arm ({', '.join(BC_CHANGE_GATE_ARMS)}) stops at an integer step past restart_source_index {idx}, and only a gate arm names one (arm {arm})")
    diff = sorted(k for k in set(child) | set(src) if k not in BC_CHANGE_FREE and not k.startswith("_") and child.get(k, _MISSING) != src.get(k, _MISSING))
    if diff:
        raise ValueError(f"{cid}: differs from its source {src_id} in {diff}; a bc_change carries the source's physics unchanged but the p boundary (free: {sorted(BC_CHANGE_FREE - {'child_id'})})")


# S50 restart probe (design research/designs/2026-12-15-S50-intact-flank-layer.md rev. 2.2 D-b (0); OI-160 D10 "probe first"): an INDEXED restart of another production child's full write (restart_source_index)
# run on to the child's end_time_s on the S50 build. Its only possible physics difference is tear_layer_width_m (the option arm; the control arm names none): restart_driver.py masks the run control (endTime,
# writeInterval, the movie/be windows) and ties a case-only `tearLayerWidth` to child.json (_mask_tear_layer). A source that names the width, or is itself a restart, is refused (its state is today's rule).
TEAR_LAYER_RESTART_KIND = "tear_layer"
TEAR_LAYER_RESTART_FREE = (BC_CHANGE_FREE - {RESISTANCE_ARM_KEY, "stop_after_step"}) | {TEAR_LAYER_KEY}


def tear_layer_restart_refusal(child: dict, series: dict, by_id: dict) -> None:
    """restart_kind tear_layer: restart_source_child another production child of the same planar Y series (no restart, no arm, no step stop, no width of its own); restart_source_index a plain int >= 1;
    restart_state_release "s34"; price_basis.start_time_s that write's time, a whole number of the source's write_interval_s inside (0, its end]; end_time_s later; every key equal to the source's but
    TEAR_LAYER_RESTART_FREE (run control, provenance, and tear_layer_width_m, whose value s50_tear_layer_refusal holds)."""
    cid = child["child_id"]
    stray = [k for k in ("restart_probe_steps", FIXED_DT_KEY, "restart_price", "restart_from_child", "restart_index", "write_every_step", CLOCK_STOP_KEY, CHAIN_KEY, S47_PASSES_KEY, RESISTANCE_ARM_KEY, "stop_after_step") if k in child]
    if stray:
        raise ValueError(f"{cid}: restart_kind {TEAR_LAYER_RESTART_KIND} is an indexed restart that changes the tear-layer width only; {stray} would be silently inert or would make it another kind")
    src_id = child.get("restart_source_child")
    src = by_id.get(src_id) if isinstance(src_id, str) else None
    if src is None or src_id == cid or src.get("series") != child["series"] or child["series"] not in Y_MM_SERIES:
        raise ValueError(f"{cid}: restart_source_child {src_id!r} must be another child_id of the same planar Y series ({', '.join(Y_MM_SERIES)})")
    if any(k in src for k in (RESTART_KIND_KEY, "restart_source_child", "stop_after_step", "restart_from_child", RESISTANCE_ARM_KEY, TEAR_LAYER_KEY)):
        raise ValueError(f"{cid}: its source {src_id} is itself a restart, a step-stopped child, an arm or names {TEAR_LAYER_KEY}; a {TEAR_LAYER_RESTART_KIND} restart starts from a production write of today's rule")
    idx = child.get("restart_source_index")
    if not _plain_int(idx) or idx < 1:
        raise ValueError(f"{cid}: restart_source_index {idx!r} must be a plain integer >= 1 (the uniform/time index of the source write; restart_driver.py refuses any other write)")
    if child.get(STATE_RELEASE_KEY) != "s34":
        raise ValueError(f"{cid}: {STATE_RELEASE_KEY} must be \"s34\" (the source session's log carries the S34 markers; restart_driver.s34_state_refusal requires them)")
    se, sw, et = src.get("end_time_s"), src.get("write_interval_s", series.get("write_interval_s")), child.get("end_time_s")
    pb = child.get("price_basis")
    t0 = pb.get("start_time_s") if isinstance(pb, dict) else None
    k = round(t0 / sw) if _is_number(t0) and _is_number(sw) and sw > 0 else 0
    if not (_is_number(se) and k >= 1 and math.isclose(t0, k * sw, rel_tol=1e-9, abs_tol=0.0) and 0 < t0 <= se):
        raise ValueError(f"{cid}: price_basis.start_time_s {t0!r} must be a full write of the source (a whole number of its write_interval_s {sw!r} inside (0, its end {se!r}]): the write at restart_source_index {idx}")
    if not _is_number(et) or not et > t0:
        raise ValueError(f"{cid}: end_time_s {et!r} must be later than the restart write {t0!r} (nothing to run)")
    diff = sorted(k for k in set(child) | set(src) if k not in TEAR_LAYER_RESTART_FREE and not k.startswith("_") and child.get(k, _MISSING) != src.get(k, _MISSING))
    if diff:
        raise ValueError(f"{cid}: differs from its source {src_id} in {diff}; a {TEAR_LAYER_RESTART_KIND} restart carries the source's physics unchanged but the tear-layer width (free: {sorted(TEAR_LAYER_RESTART_FREE - {'child_id'})})")


def adaptive_dt_refusal(child: dict, series: dict, by_id: dict) -> None:
    """The adaptive_dt kind (S37 run 1; design 2026-11-21-S37-continuous-skeleton-lumen-transition.md rev. 2 section 7, children S37_FREE, B_FREE, S37_FREE_3373, B_FREE_3373). A tarball restart of a fixed_dt WARM-UP's
    write (restart_source_child = the warm-up, restart_source_index a write of its directory) that runs the series' own ADAPTIVE step for restart_probe_steps steps (at least ADAPTIVE_DT_MIN_STEPS: G9 and G10 read steps
    200-300) and writes no per-step directories. It names NO fixed_delta_t_s, restart_price, write_every_step, sibling-restart or frame key (each would be silently inert or would change what is measured). It declares the
    release of its state: "s34" for a write the warm-up's own session wrote (its index exceeds the warm-up's restart_source_index) and "s33" for the copied start (index equal to it; restart_driver.py admits that only on
    the proof of s33_state_proof). It may name solver_library "s36" (the shipped arm, release ee3551ab) and no other. wall_budget_h in (0, ADAPTIVE_DT_WALL_MAX_H]; it names its own end_time_s."""
    cid = child["child_id"]
    for key in (FIXED_DT_KEY, "restart_price", "write_every_step", "restart_from_child", "restart_index", "frame_interval_s", "frame_fields", REPEATS_KEY):
        if key in child:
            raise ValueError(f"{cid}: {key} is refused under restart_kind adaptive_dt (the step is the series' own adaptive one and the child writes no per-step directories); here it would be silently inert or would change what is measured")
    if "restart_source_child" not in child:
        raise ValueError(f"{cid}: restart_kind adaptive_dt is a restart probe (restart_source_child, restart_source_index, restart_probe_steps); without them the kind would be silently inert")
    if child["series"] not in Y_WIDE_SERIES:
        raise ValueError(f"{cid}: restart_kind adaptive_dt is read only by the wide series {', '.join(Y_WIDE_SERIES)}; here it would be silently inert")
    src_id = child["restart_source_child"]
    src = by_id.get(src_id)
    if src is None or src_id == cid or src.get("series") != child["series"] or src.get(RESTART_KIND_KEY) != "fixed_dt" or "write_every_step" in src:
        raise ValueError(f"{cid}: restart_source_child {src_id!r} must be a fixed_dt WARM-UP of the same series (restart_kind fixed_dt, no write_every_step): an adaptive_dt child restarts the warm-up's returned write")
    steps, idx = child.get("restart_probe_steps"), child.get("restart_source_index")
    if not _plain_int(steps) or steps < ADAPTIVE_DT_MIN_STEPS:
        raise ValueError(f"{cid}: restart_probe_steps {steps!r} must be an integer of at least {ADAPTIVE_DT_MIN_STEPS} (G9 and G10 read the median dt over steps 200-300)")
    want = "s33" if idx == src.get("restart_source_index") else "s34"
    if child.get(STATE_RELEASE_KEY) != want:
        raise ValueError(f"{cid}: restart_source_index {idx!r} against the warm-up {src_id}'s own {src.get('restart_source_index')!r} makes the state's release {want!r} (equal: the copied start, written by S33; above: the warm-up's own write, S34); "
                         f"{STATE_RELEASE_KEY} is {child.get(STATE_RELEASE_KEY)!r}. restart_driver.py refuses a state whose evidence does not bear that out")
    wh = child.get("wall_budget_h")
    if isinstance(wh, bool) or not _is_number(wh) or not 0 < wh <= ADAPTIVE_DT_WALL_MAX_H:
        raise ValueError(f"{cid}: an adaptive_dt child needs wall_budget_h in (0, {ADAPTIVE_DT_WALL_MAX_H}] h (the backstop; got {wh!r})")
    if "end_time_s" not in child:
        raise ValueError(f"{cid}: an adaptive_dt child names its own end_time_s (the backstop) and no frame keys")
    lib = child.get("solver_library")
    if lib is not None and lib not in ADAPTIVE_DT_LIBRARIES:
        raise ValueError(f"{cid}: solver_library {lib!r} on an adaptive_dt child must be one of {list(ADAPTIVE_DT_LIBRARIES)} (the shipped arm of the S37 test)")


# design research/designs/2026-10-21-case-w281-soft.md (rev. 2 + amendment 2.1, APPROVED by Alireza 2026-10-21; docket research/investigations/20261021-1130-case-w281-soft/, red team 03):
# the 10x softer W_281. It is W_281 in every key but the modulus (ONE variable). The generator holds that on the CONTROLS entries, for every build, filtered or not: a copy that drifts
# in any other key (the drive, the schedule, the rupture stretch, a solver switch) is refused rather than launched, in the pattern of xu_parent_check.
WIDE_SOFT_PARENT = {"W_281_SOFT": "W_281"}
WIDE_SOFT_FACTOR = 0.1           # E1 = E2 = parent E1 x 0.1 (Alireza: "10 times softer"); G0 = E1/2 follows in the solver (phaseClotAxisymmetricFluid.C L1700-1715 refuses G0 != E1/2)
WIDE_SOFT_DIFFERS_IN = {"child_id", "role", "expectation", "price_basis.steps_upper", "price_basis.clock_stop_sets", "skeleton_law_coeffs.E1_pa", "skeleton_law_coeffs.E2_pa"}   # plus underscore notes


def wide_soft_parent_check(children: dict) -> None:
    """Each soft child equals its parent except in WIDE_SOFT_DIFFERS_IN (and underscore notes), E1 = E2 = parent E1 x WIDE_SOFT_FACTOR, and its price_basis is the chain's (the soft child
    runs 3-5 sessions, so its clock_stop_sets is not below the parent's). On the CONTROLS entries."""
    for cid, pid in WIDE_SOFT_PARENT.items():
        if cid not in children:
            continue
        child, parent = children[cid], children.get(pid)
        if parent is None:
            raise ValueError(f"{cid}: its parent {pid} is missing from the controls (wide_soft_parent_check)")
        if parent["series"] != child["series"] or child["series"] not in Y_WIDE_SERIES:
            raise ValueError(f"{cid}: its parent {pid} must be a child of the same wide series {Y_WIDE_SERIES} (got {parent['series']!r} and {child['series']!r})")
        extra = sorted(k for k in _flat_diff(child, parent) if k not in WIDE_SOFT_DIFFERS_IN and not any(part.startswith("_") for part in k.split(".")))
        if extra:
            raise ValueError(f"{cid}: differs from its parent {pid} in {', '.join(extra)} -- beyond the keys the design changes {sorted(WIDE_SOFT_DIFFERS_IN)}; the soft child is W_281 with ONE variable, the modulus "
                             f"(design 2026-10-21-case-w281-soft.md section 1)")
        want = parent["skeleton_law_coeffs"]["E1_pa"] * WIDE_SOFT_FACTOR
        e1, e2 = child["skeleton_law_coeffs"]["E1_pa"], child["skeleton_law_coeffs"]["E2_pa"]
        if not (_is_number(e1) and _is_number(e2) and math.isclose(e1, want, rel_tol=1e-12) and math.isclose(e2, want, rel_tol=1e-12)):
            raise ValueError(f"{cid}: E1_pa {e1!r} and E2_pa {e2!r} must both be {WIDE_SOFT_FACTOR:g} x {pid}'s E1 = {want!r} (linear, E1 = E2: the solver refuses G0 != E1/2, and 10x softer is the request)")
        if child["price_basis"]["clock_stop_sets"] < parent["price_basis"]["clock_stop_sets"] or child["price_basis"]["steps_upper"] < parent["price_basis"]["steps_upper"]:
            raise ValueError(f"{cid}: price_basis {child['price_basis']!r} is below its parent's {parent['price_basis']!r}: the soft child's torn set is larger, so its chain is not shorter (numerics 01 section 2; red team C2)")


Y_RT_LEG_KEYS = ("leg1", "leg2")


def y_rt_leg_refusal(child: dict, series: dict) -> None:
    """The Y restart-test B child (design 2026-10-14-case-symmetric-y-plug.md section 5 item 2; numerics 25 section 5): stop_after_step is {leg1: S1, leg2: S2}, S PER LEG, in child.json
    (restart_driver compares the dictionaries, not child.json, so the two legs run under IDENTICAL dictionaries). It has NO write_every_step: it writes as the BATCH 81 clot child does
    (runTime, 1 ms), so the leg-1 stop at step S1 is a non-write-aligned writeNow. Leg 2 is a second runner invocation with --restart-from, not a sibling restart (no restart_from_child).
    Refused anywhere but a PLUG series, where nothing would read the dict."""
    cid = child["child_id"]
    if child["series"] not in Y_PLUG_SERIES:
        raise ValueError(f"{cid}: a per-leg stop_after_step {child['stop_after_step']!r} is read only by the plug series {', '.join(Y_PLUG_SERIES)} (step_stop_watcher.py picks the leg "
                         f"from restart.json); here it would be silently inert")
    legs = child["stop_after_step"]
    if set(legs) != set(Y_RT_LEG_KEYS) or not all(_plain_int(legs[k]) for k in Y_RT_LEG_KEYS):
        raise ValueError(f"{cid}: stop_after_step {legs!r} must be exactly {{leg1: int, leg2: int}}")
    # The window is the child's own (case-engineer 33): Y80_RT_B runs 5 steps after its restart (100 -> 105), Y80_RT86_B 19 (86 -> 105, the confirming test whose leg 1 stops BEFORE the step
    # at which the reference arm's PARDISO analysis was last refreshed). y_rt_pairs_refusal ties the window to the pair's A arm; here a window shorter than 5 steps is refused.
    if not (legs["leg1"] >= 1 and legs["leg2"] - legs["leg1"] >= S25_RT1_STEPS):
        raise ValueError(f"{cid}: stop_after_step {legs!r}: leg 2 must run at least {S25_RT1_STEPS} steps after leg 1's stop (leg2 - leg1 >= {S25_RT1_STEPS}, leg1 >= 1)")
    for k in ("write_every_step", "restart_from_child", "restart_index", "frame_interval_s", "frame_fields"):
        if k in child:
            raise ValueError(f"{cid}: {k} cannot accompany a per-leg stop_after_step (the leg-2 restart is the runner's --restart-from; the writes are the clot child's runTime schedule)")
    wh = child.get("wall_budget_h")
    if isinstance(wh, bool) or not isinstance(wh, (int, float)) or not 0 < wh <= S25_RT1_WALL_BUDGET_MAX_H:
        raise ValueError(f"{cid}: a Y restart-test child needs wall_budget_h in (0, {S25_RT1_WALL_BUDGET_MAX_H}] h (the backstop; got {wh!r})")
    if "end_time_s" not in child:
        raise ValueError(f"{cid}: a Y restart-test child names its own end_time_s (the backstop), not the series'.")


def fixed_dt_controldict_apply(control: Path, child_id: str, child: dict) -> None:
    """restart_kind fixed_dt: `adjustTimeStep no; deltaT <fixed_delta_t_s>;` in system/controlDict (no solver change: foamRun reads adjustTimeStep once and, with it off, never calls setDeltaT), written AFTER the
    series' adaptive-dt block and READ BACK from the file: exactly one top-level adjustTimeStep, and it is `no`; exactly one top-level deltaT, equal to the key's own string (str(float)). Anything else is
    refused (`adjustTimeStep yes` would silently run the free step and the probe would test nothing). A child without the kind: untouched."""
    if child.get(RESTART_KIND_KEY) != "fixed_dt" and not (child.get(RESTART_KIND_KEY) in (S46_ARM_KIND, S47_ARM_KIND, S48_ARM_KIND) and FIXED_DT_KEY in child):      # s46_arm B B2 A C: the fixed 48 us step; B0 keeps the adaptive one (adaptive_dt_controldict_check does not apply to it: its dictionary IS the source's)
        return
    want = str(float(child[FIXED_DT_KEY]))
    replace_entry(control, "adjustTimeStep", "no")
    replace_entry(control, "deltaT", want)
    top = re.sub(r"//[^\n]*", "", control.read_text()).split("functions", 1)[0]
    ats, dts = re.findall(r"(?m)^\s*adjustTimeStep\s+([^;\s]+)\s*;", top), re.findall(r"(?m)^\s*deltaT\s+([^;\s]+)\s*;", top)
    if ats != ["no"] or dts != [want]:
        raise ValueError(f"{child_id}: fixed_dt controlDict reads back adjustTimeStep {ats!r} and deltaT {dts!r}, not ['no'] and [{want!r}] ({FIXED_DT_KEY})")


def adaptive_dt_controldict_check(control: Path, child_id: str, child: dict) -> None:
    """restart_kind adaptive_dt: the controlDict must keep the series' adaptive step, READ BACK from the file: exactly one top-level `adjustTimeStep yes` and one `deltaT` equal to the series' delta_t_s. The kind
    names no value of its own, so a controlDict that said `adjustTimeStep no` (or lost the key) would run a fixed step and the child would measure nothing (restart_driver.py adaptive_dt_declaration holds the same on the case). A child without the kind: untouched."""
    if child.get(RESTART_KIND_KEY) != "adaptive_dt":
        return
    top = re.sub(r"//[^\n]*", "", control.read_text()).split("functions", 1)[0]
    ats, dts = re.findall(r"(?m)^\s*adjustTimeStep\s+([^;\s]+)\s*;", top), re.findall(r"(?m)^\s*deltaT\s+([^;\s]+)\s*;", top)
    if ats != ["yes"] or len(dts) != 1:
        raise ValueError(f"{child_id}: adaptive_dt controlDict reads back adjustTimeStep {ats!r} and deltaT {dts!r}, not ['yes'] and one deltaT (the series' adaptive step)")


def rt1_controldict_apply(control: Path, child_id: str, child: dict) -> None:
    """Write the RT-1 write schedule and read it back from the file. Runs AFTER the adaptive-dt block, which sets
    writeControl adjustableRunTime for the series. The function object `stopAfterStep` is written by the wall-budget
    block (the same functions dictionary); here it is only checked."""
    if "write_every_step" not in child:
        return
    replace_entry(control, "writeControl", "timeStep")
    replace_entry(control, "writeInterval", 1)
    replace_entry(control, "purgeWrite", S25_RT1_PURGE_WRITE)
    text = re.sub(r"//[^\n]*", "", control.read_text())
    top = text.split("functions", 1)[0]
    got = (re.findall(r"(?m)^\s*writeControl\s+([^;\s]+)\s*;", top), re.findall(r"(?m)^\s*writeInterval\s+([^;\s]+)\s*;", top))
    purge = re.findall(r"(?m)^\s*purgeWrite\s+([^;\s]+)\s*;", top)
    if purge != [str(S25_RT1_PURGE_WRITE)]:
        raise ValueError(f"{child_id}: RT-1 controlDict purgeWrite {purge!r}, not {S25_RT1_PURGE_WRITE}: the last "
                         f"{S25_RT1_PURGE_WRITE} full writes must survive (N0 .. S plus the overshoot).")
    if got != (["timeStep"], ["1"]):
        raise ValueError(f"{child_id}: RT-1 controlDict writes {got!r}, not a full write at every step.")
    fo = re.search(r"(?s)\n\s*stopAfterStep\s*\{(.*?)\}", text)
    if fo is None or len(re.findall(r"\bstopAfterStep\b", text)) != 1:
        raise ValueError(f"{child_id}: RT-1 controlDict must hold exactly one stopAfterStep function object.")
    if not (re.search(r"\btype\s+stopAtFile\s*;", fo.group(1)) and re.search(r"\baction\s+writeNow\s*;", fo.group(1))):
        raise ValueError(f"{child_id}: stopAfterStep must be a stopAtFile function object with action writeNow.")
    if "adjustableRunTime" in text and not is_fixed_dt_reader(child):      # a fixed_dt reader of the wide series keeps the series' movie windows; controldict_interval_refusal reads them
        raise ValueError(f"{child_id}: RT-1 controlDict still carries adjustableRunTime (a frame or the series writer).")


# The pairs RT-1 is scored on, read by assess_case.py s25_rt1_report. Top-level `s25_rt1_pairs` of the controls:
# [{pair_id, a, b, n0, required_fields, needs_vs_nonzero}]. required_fields are the AUTO_WRITE fields that must exist in BOTH
# directories at step n0 + 5 (red team 04 #10 / change 8: thetaPendingB and thetaPendingP; networkRupture fibreRelease is BUILT IN
# since S21, so EVERY child writes them: solver .C L1202-1225 and L2917); needs_vs_nonzero makes max|Vs| > 0 at step n0 a precondition (design s7: N0 where Vs != 0).
S25_RT1_PAIR_KEYS = ("pair_id", "a", "b", "n0", "required_fields", "needs_vs_nonzero")
S25_RT1_FIELDS_ALLOWED = ("thetaPendingB", "thetaPendingP")


def s25_rt1_pairs_refusal(controls: dict) -> None:
    pairs = controls.get("s25_rt1_pairs")
    by_id = {c["child_id"]: c for c in controls["children"]}
    rt_children = sorted(cid for cid, c in by_id.items() if "write_every_step" in c and c["series"] not in Y_PLUG_SERIES   # the Y pairs are y_rt_pairs
                         and c.get(S26_CHECK_KEY) != "restart_inject"   # S26: scored by scripts/s26_do_nothing_check.py inject, not RT-1
                         and not is_fixed_dt_reader(c))   # the fixed_dt reading children are read on their own Num/D series (assess_case fixed_dt), not RT-1
    if pairs is None:
        if rt_children:
            raise ValueError(f"RT-1 children {rt_children} exist but the controls hold no s25_rt1_pairs: nothing would score them.")
        return
    if not isinstance(pairs, list) or not pairs:
        raise ValueError("s25_rt1_pairs must be a non-empty list of {pair_id, a, b, n0, required_fields, needs_vs_nonzero}.")
    seen, used = set(), []
    for i, e in enumerate(pairs):
        if not isinstance(e, dict) or set(e) != set(S25_RT1_PAIR_KEYS):
            raise ValueError(f"s25_rt1_pairs[{i}] must hold exactly {', '.join(S25_RT1_PAIR_KEYS)}; got {sorted(e) if isinstance(e, dict) else e!r}.")
        pid = e["pair_id"]
        if not isinstance(pid, str) or not pid or pid in seen:
            raise ValueError(f"s25_rt1_pairs[{i}] pair_id {pid!r} must be a non-empty string, unique.")
        seen.add(pid)
        for k in ("a", "b"):
            if e[k] not in by_id:
                raise ValueError(f"s25_rt1_pairs[{i}] ({pid}) {k} {e[k]!r} is not a child_id in the controls.")
        a, b = by_id[e["a"]], by_id[e["b"]]
        if b.get(S26_CHECK_KEY) == "restart_inject":
            raise ValueError(f"s25_rt1_pairs[{i}] ({pid}): {e['b']} is an S26 injection child (s26_colab_check restart_inject): its "
                             f"first restarted step is bounded by the injected rate, so it is not a bit-exact restart of {e['a']} by "
                             f"construction and RT-1 would fail it; it is scored by scripts/s26_do_nothing_check.py inject.")
        if b.get("restart_from_child") != e["a"] or "restart_from_child" in a:
            raise ValueError(f"s25_rt1_pairs[{i}] ({pid}): {e['b']} must restart from {e['a']} (restart_from_child), and {e['a']} must be a cold start.")
        if not _plain_int(e["n0"]) or e["n0"] != b.get("restart_index"):
            raise ValueError(f"s25_rt1_pairs[{i}] ({pid}) n0 {e['n0']!r} must equal {e['b']}'s restart_index {b.get('restart_index')!r}.")
        rf = e["required_fields"]
        if not isinstance(rf, list) or any(f not in S25_RT1_FIELDS_ALLOWED for f in rf) or len(set(rf)) != len(rf):
            raise ValueError(f"s25_rt1_pairs[{i}] ({pid}) required_fields {rf!r} must be a list of distinct names from {S25_RT1_FIELDS_ALLOWED}.")
        if not isinstance(e["needs_vs_nonzero"], bool):
            raise ValueError(f"s25_rt1_pairs[{i}] ({pid}) needs_vs_nonzero must be true or false.")
        used += [e["a"], e["b"]]
    unscored = sorted(set(rt_children) - set(used))
    if unscored or len(used) != len(set(used)):
        raise ValueError(f"every RT-1 child is in exactly one s25_rt1_pairs entry; unscored {unscored}, repeated {sorted({u for u in used if used.count(u) > 1})}.")


Y_RT_PAIR_KEYS = ("pair_id", "a", "b", "leg1_stop", "leg2_stop", "_why")
Y_RT_PAIR_OPTIONAL_KEYS = ("a_reference_step",)     # read by assess_case.y_rt_pair: the A write that stands in for step leg1_stop in RT-1a's denominator and the Vs precondition


def y_rt_pairs_refusal(controls: dict) -> None:
    """The Y restart pairs (top-level `y_rt_pairs`, read by assess_case y_rt_report): A = write_every_step with stop_after_step S2, B = per-leg stop_after_step {leg1: S1, leg2: S2}, in
    the SAME plug series with the same material and binary. A Y RT child that no pair scores, or a pair whose arms disagree with the controls, is refused."""
    by_id = {c["child_id"]: c for c in controls["children"]}
    y_rt = sorted(cid for cid, c in by_id.items() if c["series"] in Y_PLUG_SERIES and ("write_every_step" in c or isinstance(c.get("stop_after_step"), dict)))
    pairs = controls.get("y_rt_pairs")
    if pairs is None:
        if y_rt:
            raise ValueError(f"Y restart-test children {y_rt} exist but the controls hold no y_rt_pairs: nothing would score them.")
        return
    if not isinstance(pairs, list) or not pairs:
        raise ValueError("y_rt_pairs must be a non-empty list")
    seen, used_a, used_b = set(), [], []
    for i, e in enumerate(pairs):
        if not isinstance(e, dict) or not set(Y_RT_PAIR_KEYS) <= set(e) <= set(Y_RT_PAIR_KEYS) | set(Y_RT_PAIR_OPTIONAL_KEYS):
            raise ValueError(f"y_rt_pairs[{i}] must hold exactly {', '.join(Y_RT_PAIR_KEYS)} (and optionally {', '.join(Y_RT_PAIR_OPTIONAL_KEYS)}); got {sorted(e) if isinstance(e, dict) else e!r}.")
        if not isinstance(e["pair_id"], str) or not e["pair_id"] or e["pair_id"] in seen:
            raise ValueError(f"y_rt_pairs[{i}] pair_id {e['pair_id']!r} must be a non-empty string, unique.")
        seen.add(e["pair_id"])
        for k in ("a", "b"):
            if e[k] not in by_id or by_id[e[k]]["series"] not in Y_PLUG_SERIES:
                raise ValueError(f"y_rt_pairs[{i}] ({e['pair_id']}) {k} {e[k]!r} is not a child of a Y plug series.")
        a, b = by_id[e["a"]], by_id[e["b"]]
        if a["series"] != b["series"] or a.get("solver_library") != b.get("solver_library") or a.get("skeleton_law_coeffs") != b.get("skeleton_law_coeffs"):
            raise ValueError(f"y_rt_pairs[{i}] ({e['pair_id']}): {e['a']} and {e['b']} must share series, solver library and material.")
        if a.get("write_every_step") is not True or not _plain_int(a.get("stop_after_step")) or a["stop_after_step"] != e["leg2_stop"] or "restart_from_child" in a:
            raise ValueError(f"y_rt_pairs[{i}] ({e['pair_id']}): {e['a']} must be a cold start with write_every_step true and stop_after_step == leg2_stop {e['leg2_stop']!r}.")
        if b.get("stop_after_step") != {"leg1": e["leg1_stop"], "leg2": e["leg2_stop"]} or "write_every_step" in b:
            raise ValueError(f"y_rt_pairs[{i}] ({e['pair_id']}): {e['b']} must hold stop_after_step {{leg1: {e['leg1_stop']!r}, leg2: {e['leg2_stop']!r}}} and no write_every_step.")
        # A's purgeWrite keeps only the LAST S25_RT1_PURGE_WRITE full writes (steps leg2 - K + 1 .. leg2), so RT-1a's denominator and the Vs precondition can read step leg1_stop only when
        # it is among them. A pair whose leg 1 stops earlier (Y80_RT86: 86 against 96..105) names the A write that stands in for it, a_reference_step, which must be kept and not
        # before the restart point; a pair that names none with a purged leg1_stop would read a directory that does not exist (VOID on every returned run).
        k_kept = S25_RT1_PURGE_WRITE
        ref = e.get("a_reference_step")
        if "a_reference_step" in e:
            if not _plain_int(ref) or not (e["leg1_stop"] <= ref < e["leg2_stop"] and ref >= e["leg2_stop"] - k_kept + 1):
                raise ValueError(f"y_rt_pairs[{i}] ({e['pair_id']}): a_reference_step {ref!r} must be an integer in [max(leg1_stop {e['leg1_stop']!r}, leg2_stop - {k_kept} + 1), leg2_stop - 1]: "
                                 f"{e['a']}'s purgeWrite {k_kept} keeps steps {e['leg2_stop'] - k_kept + 1}..{e['leg2_stop']} only.")
        elif e["leg1_stop"] < e["leg2_stop"] - k_kept + 1:
            raise ValueError(f"y_rt_pairs[{i}] ({e['pair_id']}): leg1_stop {e['leg1_stop']!r} is before the first write {e['a']}'s purgeWrite {k_kept} keeps (step {e['leg2_stop'] - k_kept + 1}); "
                             f"name a_reference_step (a kept write at or after leg1_stop) or RT-1a would read a directory that was purged.")
        used_a.append(e["a"])
        used_b.append(e["b"])
    used = used_a + used_b
    unscored = sorted(set(y_rt) - set(used))
    # one A arm may serve several pairs (Y80_RT_A serves Y80_RT and Y80_RT86: it is deterministic and already returned), but a B arm is in exactly one pair and no child is both an A and a B
    if unscored or len(used_b) != len(set(used_b)) or set(used_a) & set(used_b):
        raise ValueError(f"every Y restart-test child is in at least one y_rt_pairs entry and a B arm in exactly one, never also an A arm; unscored {unscored}, "
                         f"repeated B arms {sorted({u for u in used_b if used_b.count(u) > 1})}, both A and B {sorted(set(used_a) & set(used_b))}.")


def y_plug_verdict_refusal(controls: dict) -> None:
    """The plug assessor's thresholds (top-level `y_plug_verdict`, read by scripts/y_gate/y_plug_assess.py through assess_case.y_plug_child and scripts/y_plug_chain.py;
    case-engineer 28). The block is validated by the assessor's OWN check_params (so a key nobody reads, a non-number, or a table the verdict cannot use is refused here,
    not on a returned run), and its per-series entries are cross-checked against the facts the generator holds: each plug series has an entry; the flow-gate series it names
    has the same mesh and the same gate-5 bias and tolerance (Q0 and FAIL 2's flux limit are formed from them)."""
    plug_children = [c for c in controls["children"] if c["series"] in Y_PLUG_SERIES and "write_every_step" not in c and not isinstance(c.get("stop_after_step"), dict)]
    block = controls.get("y_plug_verdict")
    if block is None:
        if plug_children:
            raise ValueError(f"Y plug clot children {sorted(c['child_id'] for c in plug_children)} exist but the controls hold no y_plug_verdict: nothing would score their verdict.")
        return
    import y_plug_assess
    y_plug_assess.check_params(block)
    for name, e in block["series"].items():
        flow = controls["series"].get(e["flow_gate_series"])
        plug = controls["series"].get(name)
        if flow is None or e["flow_gate_series"] not in Y_GATE_FLOW_SERIES or plug is None:
            raise ValueError(f"y_plug_verdict.series.{name}: flow_gate_series {e['flow_gate_series']!r} is not one of the flow-gate series {Y_GATE_FLOW_SERIES}")
        g5 = flow["y_gate"]["gate5"]
        if (g5["fv_bias"], g5["tol"]) != (e["gate5_fv_bias"], e["gate5_tol"]):
            raise ValueError(f"y_plug_verdict.series.{name}: gate5_fv_bias/gate5_tol {e['gate5_fv_bias']!r}/{e['gate5_tol']!r} differ from {e['flow_gate_series']}'s gate 5 "
                             f"({g5['fv_bias']!r}/{g5['tol']!r}): Q0 would not be the drive the flow gate calibrated")
        if (flow["y_gate"]["mesh"] != plug["y_gate"]["mesh"] or flow["y_gate"]["geometry_sim"] != plug["y_gate"]["geometry_sim"]
                or flow["inlet_pressure_m2_s2"] != plug["inlet_pressure_m2_s2"]
                or flow["y_gate"]["gate5"]["u_mean_sim_m_s"] != plug["y_gate"]["drive"]["u_mean_sim_m_s"]):
            raise ValueError(f"y_plug_verdict.series.{name}: {e['flow_gate_series']} and {name} do not share the mesh, the geometry, the inlet pressure and the mean velocity")


# S25 B76-5a (case-engineer 09b; design 2026-10-10-S25-arteriole-bundle rev. 2.2 section 7): the arteriole series, a free-shell
# disc in a STRAIGHT planar channel (no throat) at S25's units. It is a free-shell series (every refusal below applies to it)
# with the extras s25_5a_refusal() adds.
S25_5A_SERIES = ("s25_5a",)
FREE_SHELL_SERIES = ("throat_free_shell",) + S25_5A_SERIES


def free_shell_series_refusal(child: dict, series: dict) -> None:
    """The free, shell-only disc at the throat opening (design
    2026-10-02-case-free-shell-throat, rev. 3; DECISIONS 2026-10-02;
    red team 03 STOP, red team 04 PROCEED WITH CHANGES). Every way this
    series' central claim -- a clot held by nothing but drag, from step 1 --
    can be silently undone by a dictionary edit."""
    cid = child["child_id"]
    if series.get("wall_condition") != "clotWallAdhesion":
        raise ValueError(
            f"{cid}: must use clotWallAdhesion; a fixedValue (non-adhesive) "
            f"wall emits no PHASE_CLOT_DEBOND, so V1/V6 could not be read, "
            f"and a fixedValue Us pin on an UNBONDED clot is read by "
            f"solveSkeleton (design S5)."
        )
    if not series.get("wall_bond_free"):
        raise ValueError(
            f"{cid}: wall_bond_free must be true; with no injury entry the "
            f"condition latches every face under the clot as bonded at its "
            f"first evaluation (red team 03 F1)."
        )
    if not series.get("top_wall_adhesion"):
        raise ValueError(
            f"{cid}: top_wall_adhesion must be true; any wall patch that is "
            f"not clotWallAdhesion supports every clot cell touching it "
            f"(the weld branch, red team 03 F2)."
        )
    if series.get("core_shell"):
        raise ValueError(
            f"{cid}: core_shell must be false; a free shell fragment has no "
            f"core (design S3: 'core_shell false')."
        )
    # The clot the case is BUILT with: the series' override, then the
    # child's (the same merge, in the same order, as the geometry stage).
    clot = {k: v for k, v in series.get("clot_override", {}).items()
            if not k.startswith("_")}
    clot.update({k: v for k, v in child.get("clot_override", {}).items()
                 if not k.startswith("_")})
    if clot.get("shape") != "disc":
        raise ValueError(f"{cid}: the free-shell clot is the disc shape.")
    if clot.get("core_radius_m") is not None:
        raise ValueError(f"{cid}: a disc must not declare core_radius_m.")
    # THE TWO-WALL GAP RULE (design 2026-10-05-case-free-shell-centred-s19b
    # rev. 3, section 2.1; red team 01 change 9) replaces the refusal of
    # rests_on_wall false. The placement must be DECLARED either way: true
    # is P1 (a zero bottom gap, and only that); false is a free disc held to
    # the 3-epsilonC floor at BOTH walls -- the true distance to the curved
    # top wall and the bottom gap -- by the disc branch of the geometry
    # stage, which refuses either gap below 3.0 interface widths.
    if not isinstance(clot.get("rests_on_wall"), bool):
        raise ValueError(
            f"{cid}: rests_on_wall must be declared true (P1, resting on the "
            f"bottom wall) or false (free, >= 3 epsilonC from both walls).")
    if series.get("growth") is not False:
        raise ValueError(
            f"{cid}: growth must be false; a detached embolus fragment does "
            f"not grow (design S3, 'growth and platelet kinetics off by "
            f"their named keys')."
        )
    if child.get("platelet_transport_only") is not True:
        raise ValueError(
            f"{cid}: platelet_transport_only must be true, or the transfer "
            f"driver still binds platelets with growth off (.C L14018)."
        )
    if child.get("platelet_inlet_density_m3") != 0.0:
        raise ValueError(
            f"{cid}: platelet_inlet_density_m3 must be 0.0: no platelet "
            f"inflow (an embolus fragment's kinetics are off)."
        )
    if series.get("pressure_driven") is not True:
        raise ValueError(
            f"{cid}: this series is pressure-driven (Alireza, DECISIONS "
            f"2026-10-02): a velocity inlet cannot show occlusion."
        )
    if "inlet_pressure_m2_s2" not in series:
        raise ValueError(f"{cid}: must declare the series' inlet_pressure_m2_s2.")
    if not series.get("flow_axis"):
        raise ValueError(
            f"{cid}: must declare its own flow_axis (the global one tabulates "
            f"U for a 60 um channel and has no 250 1/s entry)."
        )
    # The bookkeeping shear rate the series' flow_axis is checked against. throat_free_shell is Alireza's venous 250 1/s
    # (DECISIONS 2026-10-02); a series that is pressure-driven at another operating point declares its own, and the flow
    # it actually gets is whatever the inlet pressure gives (the inlet velocity is zeroGradient).
    _want_gamma = series.get("free_shell_wall_shear_rate_1_s", 250.0)
    if child.get("wall_shear_rate_1_s") != _want_gamma:
        raise ValueError(
            f"{cid}: wall_shear_rate_1_s must be {_want_gamma} 1/s for series {child['series']!r} "
            f"(250 for the venous throat series: Alireza, DECISIONS 2026-10-02)."
        )
    if not series.get("step1_watcher"):
        raise ValueError(
            f"{cid}: must declare step1_watcher true; editing controlDict "
            f"mid-run does nothing (runTimeModifiable false), so the stop "
            f"goes through stopAtFile and a background watcher, or a latch "
            f"failure costs the full wall budget instead of minutes (red "
            f"team 03 #3)."
        )
    if "wall_budget_h" not in child:
        raise ValueError(f"{cid}: must declare wall_budget_h.")
    if child.get("homogeneous_stiffness_endpoint"):
        raise ValueError(
            f"{cid}: homogeneous_stiffness_endpoint is meaningful only with "
            f"a core; this clot has none."
        )
    if child.get("release_core_exempt") is not None:
        raise ValueError(
            f"{cid}: release_core_exempt is ANDed with coreShell in both of "
            f"its readers; this series has no core, so it must be omitted, "
            f"not declared."
        )


def xu_parent_check(children: dict) -> None:
    """Each Xu child is em76 except in XU_PARENT_DIFFERS_IN, and the Xu
    siblings differ only in the shear rate. On the CONTROLS entries, for every
    build, filtered or not."""
    xu = sorted(c for c, v in children.items() if v["series"] in XU_SERIES)
    if not xu:
        return
    if XU_PARENT not in children:
        raise ValueError(f"Xu parent check: {XU_PARENT} is missing from the controls.")
    for cid in xu:
        extra = sorted(_flat_diff(children[cid], children[XU_PARENT])
                       - XU_PARENT_DIFFERS_IN)
        if extra:
            raise ValueError(
                f"Xu parent check: {cid} differs from {XU_PARENT} in "
                f"{', '.join(extra)} -- beyond the keys the design changes "
                f"(design section 1).")
    # xu5_id is the V21-7 identity twin of xu5_g250 (S21 section 1.1): it differs from the
    # parent only in its window, which the parent comparison above already bounds.
    sib = [c for c in xu if c != "xu5_id"]
    for cid in sib[1:]:
        extra = sorted(_flat_diff(children[cid], children[sib[0]])
                       - XU_SIBLINGS_DIFFER_IN)
        if extra:
            raise ValueError(
                f"Xu parent check: {cid} differs from {sib[0]} in "
                f"{', '.join(extra)}; the four children differ only in the "
                f"shear rate (BRIEF: one variable).")


def dome_floors(child_id: str, g: dict, clot: dict) -> dict:
    """The resolution floors of the halfEllipseDome, refused at generation on
    the shape the initialiser draws (mural_init, the same function):
      - the lumen gap above the dome is >= 3 epsilonC;
      - the core is buried: the clot's signed distance at every sample of the
        core's arc is <= -3 epsilonC. The clot's signed distance is convex
        (a convex region) and so is the core, so its maximum over the core is
        on the core's boundary; the base segment lies between the two arc
        end points. Hence every core cell has c <= tanh(-3) = -0.995 -- the
        initialiser's own 'exposed' guard (c > -0.9) cannot fire;
      - the attachment guard: the wall-row cell centre under the dome reaches
        c <= -0.9 (the initialiser refuses otherwise), and the top-row cells
        stay c >= 0.9 (a one-sided clot, not a bridge).
    Returns the margins for the record."""
    eps = g["interface_width_m"]
    samples = int(clot["signed_distance_samples"])
    x0, a, b = g["injury_centre_x_m"], clot["half_length_m"], clot["height_m"]
    if not math.isclose(2.0 * a, g["injury_length_m"], rel_tol=1e-9):
        raise ValueError(
            f"{child_id}: 2 * half_length_m {2.0 * a} must equal "
            f"injury_length_m {g['injury_length_m']} (the footprint is the injury).")
    for key in ("core_centre_x_m", "core_half_length_m", "core_height_m"):
        if clot.get(key) is None:
            raise ValueError(f"{child_id}: halfEllipseDome needs {key}.")
    gap = g["channel_height_m"] - b
    if gap < 3.0 * eps:
        raise ValueError(
            f"{child_id}: the lumen above the dome is {gap:.3g} m = "
            f"{gap / eps:.2f} interface widths, below the 3.0 floor.")
    cpx, cpy = mural_init.half_ellipse_arc(
        clot["core_centre_x_m"], clot["core_half_length_m"],
        clot["core_height_m"], samples)
    d_core = mural_init.half_ellipse_signed_distance(
        list(zip(cpx, cpy)), x0, a, b, samples)
    clearance = -max(d_core)
    if clearance < 3.0 * eps:
        raise ValueError(
            f"{child_id}: the core's nearest point is {clearance:.3g} m inside "
            f"the clot surface = {clearance / eps:.2f} interface widths, below "
            f"the 3.0 floor (a core must be buried in bulk clot).")
    h, nx = g["h_m"], int(g["nx"])
    wall = [((i + 0.5) * h, 0.5 * h) for i in range(nx)]
    top = [((i + 0.5) * h, g["channel_height_m"] - 0.5 * h) for i in range(nx)]
    c_wall = min(math.tanh(d / eps) for d in
                 mural_init.half_ellipse_signed_distance(wall, x0, a, b, samples))
    c_top = min(math.tanh(d / eps) for d in
                mural_init.half_ellipse_signed_distance(top, x0, a, b, samples))
    if c_wall > -0.9:
        raise ValueError(
            f"{child_id}: the dome does not attach: min c on the wall row is "
            f"{c_wall:.4f}, above the initialiser's -0.9 guard.")
    if c_top < 0.9:
        raise ValueError(
            f"{child_id}: the dome reaches the top wall (min c there "
            f"{c_top:.4f}); it must be one-sided.")
    return {"lumen_gap_m": gap, "lumen_gap_interface_widths": gap / eps,
            "core_clearance_m": clearance,
            "core_clearance_interface_widths": clearance / eps,
            "c_min_wall_row": c_wall, "c_min_top_row": c_top}














def validate_stage2_platelet(child: dict, content_operator: str) -> None:
    """Every Stage 2 misconfiguration that would RUN rather than fail.

    Each of these is refused at generation, on the machine that can fix it,
    rather than in Colab. The expensive ones are the last two: they do not
    crash, they produce a clean-looking null.
    """
    cid = child.get("child_id")



    convention = str('intrinsic')
    if convention not in ("intrinsic", "superficial"):
        raise SystemExit(
            "child %s: platelet_flux_convention must be 'intrinsic' or "
            "'superficial'; found %r. There is no default -- the wrong one "
            "is an EXACT factor of eps and is invisible in uniform fields."
            % (cid, convention)
        )

    if "platelet_number_density_m3" not in child:
        raise SystemExit(
            "child %s: platelet_content_model requires "
            "platelet_number_density_m3. nP is READ_IF_PRESENT and defaults "
            "to ZERO, and unlike thetaC/thetaH the solver does not seed it -- "
            "so omitting it runs a case with no platelets and reports a "
            "clean null instead of failing." % (cid,)
        )
    if float(child["platelet_number_density_m3"]) <= 0:
        raise SystemExit(
            "child %s: platelet_number_density_m3 must be > 0; found %r. "
            "Zero is the failure this check exists to prevent."
            % (cid, child["platelet_number_density_m3"])
        )
    if float(child.get("platelet_bind_rate", 0.0)) <= 0 and not child.get(
            "platelet_transport_only", False):
        raise SystemExit(
            "child %s: platelet_bind_rate must be > 0 for the accepted "
            "transfer to deposit anything. With lambda = 0 the run is a "
            "transport-only case and should say so via "
            "platelet_transport_only." % (cid,)
        )

    # ---- THE LOCALISATION MODE ----
    #
    # Validated against the same explicit list the solver validates, because a
    # child whose manifest claims "interface" but whose spelling slipped would
    # run the unlocalised path and be read as a localiser that did not work.
    localisation = str('interface')
    if localisation not in ("uniform", "interface"):
        raise SystemExit(
            "child %s: platelet_bind_localisation must be 'uniform' or "
            "'interface'; found %r" % (cid, localisation)
        )
    if localisation == "interface":
        if "platelet_adhesion_speed" not in child:
            raise SystemExit(
                "child %s: platelet_bind_localisation 'interface' requires "
                "platelet_adhesion_speed [m/s] (negative reuses the v2 "
                "closure adhesionSpeedEff)." % (cid,)
            )
        if float(child["platelet_adhesion_speed"]) == 0:
            raise SystemExit(
                "child %s: platelet_adhesion_speed is exactly 0, which "
                "deposits nothing anywhere." % (cid,)
            )

    # ---- THE UNLOCALISED-DEPOSITION CEILING ----
    #
    # The Stage 2 accepted transfer has NO spatial localiser: lambda is a
    # uniform scalar, dB applies in every cell, and the capacity term
    # (thetaMax - theta)/Y is LARGEST where there is no clot -- so deposition
    # is fastest in the lumen. The controlled specification requires the
    # opposite: AM2020-phase-clot-v1 (P) localises uptake by a surface delta,
    # delta_Gamma[(k(s) + V_n - u.n) w], and v2 carries "the interface-delta
    # construction" forward unchanged. The solver already implements that for
    # the LEGACY path -- "the platelet equation removes delta_Gamma*kEff*w"
    # -- using interfaceDelta_ = 0.5*|grad c|. Stage 2 kept the conservation
    # pairing and dropped the localisation.
    #
    # Until that is repaired, a Stage 2 child is only honest while its
    # deposition is SMALL: small enough that the unphysical lumen growth stays
    # far below the quantity being measured. The C1 weight discrepancy is
    # 7.41e-03 in volume fraction (run 20260909-182243, em27), so the ceiling
    # below sits about seven times under it.
    #
    # This is a KNIFE EDGE, which is why it is a refusal and not a comment:
    # em29 is safe at lambda = 42 because Y*lambda*T*nP = 4.2e-05. Raising
    # lambda to get "realistic" growth is the obvious next edit and is exactly
    # what must not happen silently.
    # REPAIRED 2026-09-15: the ceiling exists because the transfer had no
    # localiser. Under "interface" it now has the specified one, so the
    # ceiling does not apply -- the uniform-gain figure it computes is not
    # even the right quantity there (the rate is kEff*interfaceDelta_, which
    # is zero away from the interface). It still applies, unchanged, to every
    # "uniform" child, and that is now the only mode it can reach.
    end_time = float(child.get("end_time_s", 0.0))


def write_platelet_number_density(case: Path, value: float, inlet_value: float, wall_patches: tuple = ("bottom", "top")) -> None:
    """Write 0/nP with the PLANAR patch names this case's mesh actually has.

    WHY THIS EXISTS AND WHY IT REFUSES A MISSING VALUE. nP is READ_IF_PRESENT
    in the solver and defaults to ZERO, and nothing seeds it -- unlike thetaC
    and thetaH, which the solver seeds from theta_ref*chi when contentModel is
    on. So a Stage 2 case that forgets this field runs with no platelets:
    dB = 0, no deposition, no growth, and a log that reads as a clean result
    rather than a misconfiguration. That is the "multiply by zero" trap the
    carrier gate already hit once, where every arm returned identical fields
    because the quantity under test was zero everywhere.

    THE PATCH NAMES ARE THE PLANAR ONES, NOT THE TEMPLATE'S. The shared
    template is the axisymmetric straight tube -- inlet/outlet/wall/axis with
    wedge front and back -- and this case's mesh is the planar slab
    mural_gen.planar_mesh() writes: inlet/outlet/bottom/top with EMPTY front
    and back. Copying the template's boundary block would name patches that do
    not exist and fatal at run time. The entries below mirror 0/w, which is
    the same kind of field: platelets enter at the inlet at the reference
    concentration, everything else zeroGradient.
    """
    source = TEMPLATE / "0" / "w"
    if not source.is_file():
        raise SystemExit(f"missing template field for nP structure: {source}")
    text = source.read_text()
    text = re.sub(r"(?m)^(\s*)object\s+w;", r"\1object nP;", text)
    text = re.sub(r"(?m)^dimensions\s+\[[^\]]*\];",
                  "dimensions [0 -3 0 0 0 0 0];", text)
    text = re.sub(r"(?m)^internalField\s+[^;]+;",
                  f"internalField uniform {value!r};", text)
    target = case / "0" / "nP"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text)
    walls = "".join(f"    {w} {{ type zeroGradient; }}\n" for w in wall_patches)
    mural_gen.field_boundary(target, f"""    inlet {{ type fixedValue; value uniform {inlet_value!r}; }}
    outlet {{ type zeroGradient; }}
{walls}    front {{ type empty; }}
    back {{ type empty; }}""")


# =====================================================================================================================
# THE Y-BIFURCATION GEOMETRY GATE (design research/designs/2026-10-14-case-y-bifurcation-gate.md rev. 2.1; Route B, flow only;
# Alireza approved it as designed 2026-10-14). ONE child on an EXTERNAL mesh: the 15-block blockMeshDict of docket probes/na09_blockMeshDict,
# copied BYTE FOR BYTE (constant/yGate/na09_blockMeshDict, pinned by sha256 in the series' y_gate block) instead of the structured
# nx x ny block mural_gen.planar_mesh() writes. Everything else is this pipeline's: the template's dictionaries, the S25 5a dictionary keys,
# mural_gen.field_boundary() for the boundary conditions, the solver, the runner, the assessor and the package.
#
# WHAT IT REPLACES FOR THIS SERIES ONLY (every other child's generation is untouched; tests/negatives in dry_run.py `ygen`):
#   the structured-geometry checks (nx*ny*nz, h = channel/ny), the gamma-dot/U check, mural_gen.configure_fields (patch names top/bottom),
#   nP's patch names, the mural clot initialiser (no clot), seed_stage2_content's patch names, the function objects (flux objects only: no
#   stopWatcher, no probes at channel coordinates), the write schedule (runTime at tau1, not adjustableRunTime) and nNonOrthogonalCorrectors.
# =====================================================================================================================
# THE SYMMETRIC Y (design research/designs/2026-10-14-case-symmetric-y-plug.md rev. 2.1; Alireza 2026-10-14 'Approve as designed'): two more flow-gate series on the
# f = 2 meshes (one per geometry; BATCH 80) and two PLUG series (the free occlusive plug on the same meshes; the restart pair and the BATCH 81 clots). Every one of them
# carries a `y_gate` block and is generated by the Y path below. A FLOW series' y_gate holds the gates; a PLUG series' y_gate says `"kind": "plug"` and holds the mesh,
# the geometry and the drive only (the plug assessor, not the gate report, scores its children).
Y_GATE_FLOW_SERIES = ("s25_ygate", "s25_ys794", "s25_ys850")
Y_PLUG_SERIES = ("s25_ys794_plug", "s25_ys850_plug")
# BATCH 86 (design research/designs/2026-10-18-case-y-wide-clot-nofriction.md rev. 2 + 2.1): the WIDE-CLOT series, the third Y kind (`y_gate.kind` "wide"; it replaces BATCH 85's `saddle`
# kind, whose children are retired): a stadium clot 2 D0 long on the f = 1 YS794 mesh (constant/yGate/na21_*), FLUID ON EVERY SIDE by the ROW RULE (>= 3 rows with q > 0.5 to each wall,
# MEASURED on the generated q), carried by the PRESSURE drive (p_in per child), written on per-child schedules whose every interval is >= 20 dtMax (see the wide section below).
# Y_MM (design 2026-11-09-case-y-mm-clot.md): a wide-kind series with a resistive inlet and one stock-solver child (the block "THE Y_MM SERIES" below)
Y_MM_SERIES = ("y_mm", "y_mca", "y_mcu", "y_mca_2h")      # y_mca_2h: OI-160 h/2h, y_mca on the coarsened dictionary (Y_MM_COARSE_SERIES below); y_mca: design 2026-11-12-case-y-mca-stiff-clot.md, the same chain on the measured-angle Y (scripts/y_gate/y_mca_mesh.py) with the 29.3 kPa clot;
# y_mcu: design 2026-11-12-case-y-mcu-unequal-daughters.md, the y_mca chain on the unequal-daughter Y (0.8750 / 0.5833 D0, y_mca_mesh.WIDTHS_D0)
Y_WIDE_SERIES = ("s262_wideclot",) + Y_MM_SERIES
Y_GATE_SERIES = Y_GATE_FLOW_SERIES + Y_PLUG_SERIES + Y_WIDE_SERIES
Y_GATE_STALE_GEOMETRY = ("nx", "ny", "channel_length_m", "channel_height_m", "injury_length_m", "injury_centre_x_m")
Y_GATE_BLOCKS = ("mesh", "geometry_sim", "gate2", "gate3", "gate4", "gate5", "gate6", "gate7")
Y_PLUG_BLOCKS = ("mesh", "geometry_sim", "drive")
Y_WIDE_BLOCKS = ("mesh", "geometry_sim", "drive", "wide")
Y_GATE_ONLY_BLOCKS = ("gate2", "gate3", "gate4", "gate5", "gate6", "gate7")
PER_TIME_DIR_CELLS = 31360          # the mesh behind PER_TIME_DIR_GB (run 20260906-004750)
# One full write of a Y child, measured: run 20261015-233526, Y80_RT86_B/0.0006492563073, the 59 files summed from the returned tar (22,694,452 bytes, decimal GB), 19728 cells.
Y_PER_TIME_DIR_GB = 22.694452 / 1000.0
Y_PER_TIME_DIR_CELLS = 19728
Y_GATE_PATCHES = ("inlet", "outlet", "wall", "front", "back")
# THE PATCH x FIELD TABLE (design section 3), the types the generator writes and reads back. Anything beyond fixedValue, zeroGradient,
# noSlip and empty was read in /Volumes/OpenFOAM-13/source (pressureInletOutletVelocity: phi default "phi", tangentialVelocity optional,
# `value` required) or in the project's own clotWallAdhesionFvPatchVectorField.C L50-L135 (adhesiveStrength > 0 required, sigma, q,
# injury, bonded optional, `value` optional; the keys c and clotThreshold are REFUSED by it).
_ZG = {"inlet": "zeroGradient", "outlet": "zeroGradient", "wall": "zeroGradient", "front": "empty", "back": "empty"}
Y_GATE_BCS = {
    "U": {"inlet": "zeroGradient", "outlet": "pressureInletOutletVelocity", "wall": "noSlip", "front": "empty", "back": "empty"},
    "p": {"inlet": "fixedValue", "outlet": "fixedValue", "wall": "zeroGradient", "front": "empty", "back": "empty"},
    "Us": {"inlet": "zeroGradient", "outlet": "zeroGradient", "wall": "clotWallAdhesion", "front": "empty", "back": "empty"},
    "w": {"inlet": "fixedValue", "outlet": "zeroGradient", "wall": "zeroGradient", "front": "empty", "back": "empty"},
    "nP": {"inlet": "fixedValue", "outlet": "zeroGradient", "wall": "zeroGradient", "front": "empty", "back": "empty"},
    "c": dict(_ZG), "Dg": dict(_ZG), "H": dict(_ZG), "muC": dict(_ZG), "thetaC": dict(_ZG), "thetaH": dict(_ZG),
}
# THE WIDE SERIES' TABLE (BATCH 86, design section 2: "inlet: p fixedValue p_in, U zeroGradient; outlets: p fixedValue 0, U zeroGradient; wall: noSlip"): the gate table with U zeroGradient
# at the outlets too, instead of pressureInletOutletVelocity. Read in the project's own block check (phaseClotAxisymmetricFluid.C L16205-16260): p takes fixedValue or zeroGradient on every
# patch, and an assignable U patch (zeroGradient is) takes zeroGradient or pressureInletOutletVelocity with zeroGradient Vs, which the Us table holds. NO RUN has used U zeroGradient at an
# outlet of the Y (B80/B81 used pressureInletOutletVelocity): the BATCH 86 dry run is its first test.
Y_WIDE_BCS = {f: dict(b) for f, b in Y_GATE_BCS.items()}
Y_WIDE_BCS["U"]["outlet"] = "zeroGradient"
# Y_MM (design 2026-11-09 sections 1 and 5): the wide table with the p inlet a stock fanPressure (p = P - R Q - |U|^2/2; keywords read in /Volumes/OpenFOAM-13/source, scripts/y_gate/y_mm.py),
# and the two fields of the stock steady child MM_STEADY.
Y_MM_BCS = {f: dict(b) for f, b in Y_WIDE_BCS.items()}
Y_MM_BCS["p"]["inlet"] = "fanPressure"
Y_MM_STEADY_BCS = {"U": dict(Y_MM_BCS["U"]), "p": dict(Y_MM_BCS["p"])}
# AMENDMENT 3 (docket research/investigations/20261110-1700-20261110-mm-steady-diverged/, DECISIONS D1): the STEADY child takes a VELOCITY inlet, U fixedValue uniform (v_bar 0 0) and p zeroGradient (launch 1's
# fanPressure steady diverged from iteration 1). MM_GATE and MM_LT keep Y_MM_BCS (p fanPressure, U zeroGradient). The inlet U is read back against v_bar by y_gate_readback_fields(inlet_u=...).
Y_MM_STEADY_BCS["U"]["inlet"] = "fixedValue"
Y_MM_STEADY_BCS["p"]["inlet"] = "zeroGradient"


def _sha256_file(path: Path) -> str:
    import hashlib
    return hashlib.sha256(path.read_bytes()).hexdigest()


def y_series_kind(ext: dict | None) -> str | None:
    """None for a non-Y series; 'gate' for a flow-gate series (the y_gate block has no `kind`: B79's is byte-identical); 'plug' for a plug series."""
    if ext is None:
        return None
    return ext.get("kind", "gate")


def y_drive(ext: dict) -> dict:
    """The block that holds the parent mean velocity: the gate series' gate5, the plug series' drive."""
    return ext["gate5"] if y_series_kind(ext) == "gate" else ext["drive"]


def y_dict_facts(text: str) -> dict:
    """What the pinned blockMeshDict says about itself, so that nothing here is typed twice: N = the cells across the parent (blocks Up0 + Ce0 + Lo0, the second cell count),
    d1 (Up3 + C3) and d2 (C4 + Lo3), and the z extent (the vertices' z, written `// i Name` per line). All three Y dictionaries (na09, na22 YS794/YS850 h2) carry these
    labels (checked); a dictionary without them is refused."""
    blocks = {n: (int(a), int(b), int(c)) for _v, a, b, c, n in re.findall(
        r"hex\s*\(([\d\s]+)\)\s*\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)\s*simpleGrading\s*\([^)]*\)\s*//\s*(\w+)", text)}
    need = ("Up0", "Ce0", "Lo0", "Up3", "C3", "C4", "Lo3")
    if [n for n in need if n not in blocks]:
        raise ValueError(f"the blockMeshDict lacks the labelled blocks {[n for n in need if n not in blocks]}; N cannot be derived")
    if any(blocks[n][2] != 1 for n in blocks):
        raise ValueError("a block has more than one cell in z; the Y mesh is one cell deep")
    zs = [float(z) for _x, _y, z in re.findall(r"\(\s*([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s*\)\s*//\s*\d+\s+\w+", text)]
    ctm = float(re.search(r"convertToMeters\s+([-+0-9.eE]+)", text).group(1))
    return {"N": [blocks["Up0"][1] + blocks["Ce0"][1] + blocks["Lo0"][1], blocks["Up3"][1] + blocks["C3"][1], blocks["C4"][1] + blocks["Lo3"][1]],
            "depth_m": (max(zs) - min(zs)) * ctm}


def y_gate_series_refusal(name: str, series: dict) -> None:
    """Every way the Y series' keys could be silently inert, stale or inconsistent, on the CONTROLS entry. `y_gate` and
    `non_orthogonal_correctors` are read ONLY for the Y series, and required there."""
    is_y = name in Y_GATE_SERIES
    for key in ("y_gate", "non_orthogonal_correctors"):
        if (key in series) != is_y:
            raise ValueError(
                f"series {name}: {key} is "
                + ("required by the Y series (it is read by the generator and the assessor)" if is_y else
                   "read only for the Y series " + ", ".join(Y_GATE_SERIES) + "; here it would be silently inert"))
    if ("y_mm" in series) != (name in Y_MM_SERIES):
        raise ValueError(f"series {name}: y_mm is "
                         + ("required by the Y_MM series (the units map, the resistive inlet and the material the generator reads)" if name in Y_MM_SERIES else
                            "read only for the series " + ", ".join(Y_MM_SERIES) + "; here it would be silently inert"))
    if not is_y:
        return
    y = series["y_gate"]
    kind = y_series_kind(y)
    want_kind = "plug" if name in Y_PLUG_SERIES else "wide" if name in Y_WIDE_SERIES else "gate"
    if kind != want_kind:
        raise ValueError(f"series {name}: y_gate.kind {y.get('kind')!r} must be 'plug' for the plug series {Y_PLUG_SERIES}, 'wide' for the wide series {Y_WIDE_SERIES} "
                         f"and absent for the flow series {Y_GATE_FLOW_SERIES}")
    blocks = {"gate": Y_GATE_BLOCKS, "plug": Y_PLUG_BLOCKS, "wide": Y_WIDE_BLOCKS}[kind]
    missing = [b for b in blocks if not isinstance(y.get(b), dict)]
    if missing:
        raise ValueError(f"series {name}: y_gate lacks the blocks {missing}")
    if kind == "wide":
        stray = sorted(k for k in y if not k.startswith("_") and k not in blocks + ("kind",))
        if stray:
            raise ValueError(f"series {name}: y_gate holds {stray}, which the wide series never reads (silently inert; BATCH 85's `saddle` block is gone)")
    extra = [b for b in ((Y_GATE_ONLY_BLOCKS + (("wide",) if kind != "wide" else ())) if kind != "gate" else ("drive", "wide")) if b in y]
    if extra:
        raise ValueError(f"series {name}: y_gate holds {extra}, which the {kind} series never reads (silently inert)")
    n = series["non_orthogonal_correctors"]
    if isinstance(n, bool) or not isinstance(n, int) or n < 0:
        raise ValueError(f"series {name}: non_orthogonal_correctors {n!r} must be an integer >= 0")
    for key, want in (("pressure_driven", True), ("adjust_time_step", True), ("wall_bond_free", True), ("growth", False),
                      ("core_shell", False)):
        if bool(series.get(key)) != want:
            raise ValueError(f"series {name}: {key} must be {want} (a pressure-driven, content-free-wall Y series; the plug is free: no bond)")
    if series.get("step1_watcher"):
        raise ValueError(f"series {name}: step1_watcher must be off: clot_free_watcher.py waits for a clot's V1 key and would "
                         f"either stop a clot-free run or wait on a log line that never comes")
    if series.get("wall_condition") != "clotWallAdhesion":
        raise ValueError(f"series {name}: wall_condition must be clotWallAdhesion (design section 3: Us on the wall)")
    m = y["mesh"]
    pins = (("blockMeshDict", "blockMeshDict_sha256"), ("points_ref", "points_ref_sha256"))
    if kind == "wide":
        pins += (("cells_ref", "cells_ref_sha256"), ("wall_ref", "wall_ref_sha256"), ("quads_ref", "quads_ref_sha256"))
    elif any(k in m for k in ("cells_ref", "wall_ref", "quads_ref")):
        raise ValueError(f"series {name}: y_gate.mesh holds cells_ref / wall_ref / quads_ref, which only the wide series reads (silently inert here)")
    for rel_key, sha_key in pins:
        f = CASE / m[rel_key]
        if not f.is_file():
            raise ValueError(f"series {name}: y_gate.mesh.{rel_key} {m[rel_key]!r} is not in the case ({f})")
        if _sha256_file(f) != m[sha_key]:
            raise ValueError(f"series {name}: {m[rel_key]} is not the pinned file (sha256 {_sha256_file(f)} != {m[sha_key]}); the "
                             f"dictionary is copied byte for byte and never regenerated")
    geo = series["geometry_override"]
    if geo.get("expected_cell_count") != m["counts"]["nCells"]:
        raise ValueError(f"series {name}: geometry_override.expected_cell_count {geo.get('expected_cell_count')!r} != the mesh's "
                         f"{m['counts']['nCells']}")
    stale = [k for k in Y_GATE_STALE_GEOMETRY if geo.get(k) is not None]
    if stale:
        raise ValueError(f"series {name}: geometry_override sets {stale}, which have no meaning on an unstructured mesh and are read by "
                         f"nothing in the Y path; they must be null")
    if set(m["patches"]) != set(Y_GATE_PATCHES):
        raise ValueError(f"series {name}: y_gate.mesh.patches {sorted(m['patches'])} != {sorted(Y_GATE_PATCHES)}")
    geo_s = y["geometry_sim"]
    # The y-geometry keys of the series (design section 9): h_m, interface_width_m, ell_m, depth_m, read from geometry_override. depth_m and N are the DICTIONARY's own,
    # re-derived here from the pinned file, never trusted from a second copy; ell = eps/2 (design section 2; BATCH 79 too); eps/h >= 4 is the generator's floor (main).
    facts = y_dict_facts((CASE / m["blockMeshDict"]).read_text())
    for key in ("h_m", "interface_width_m", "ell_m", "depth_m"):
        if not isinstance(geo.get(key), (int, float)) or isinstance(geo.get(key), bool) or not geo[key] > 0:
            raise ValueError(f"series {name}: geometry_override.{key} {geo.get(key)!r} must be a positive number (the Y path reads it)")
    if not math.isclose(geo["ell_m"], 0.5 * geo["interface_width_m"], rel_tol=1e-9):
        raise ValueError(f"series {name}: geometry_override.ell_m {geo['ell_m']} != interface_width_m/2 = {0.5 * geo['interface_width_m']} (design section 2: ell = eps/2)")
    for what, got in (("geometry_override.depth_m", geo["depth_m"]), ("geometry_sim.depth_m", geo_s.get("depth_m"))):
        if not isinstance(got, (int, float)) or not math.isclose(got, facts["depth_m"], rel_tol=1e-9):
            raise ValueError(f"series {name}: {what} {got!r} != the dictionary's z extent {facts['depth_m']!r}")
    if geo_s.get("N") != facts["N"]:
        raise ValueError(f"series {name}: geometry_sim.N {geo_s.get('N')!r} != the cells across the parent, d1 and d2 of the pinned dictionary {facts['N']} (its blocks Up0+Ce0+Lo0, Up3+C3, C4+Lo3)")
    symmetric = geo_s["d1_over_D0"] == geo_s["d2_over_D0"] and geo_s["axes_deg"]["d1"] == -geo_s["axes_deg"]["d2"]
    if ("mirror_tol_m" in m) != symmetric:
        raise ValueError(f"series {name}: y_gate.mesh.mirror_tol_m is "
                         + ("required by a symmetric geometry (design 6 A item 1: the mirror check)" if symmetric else
                            "read only for a symmetric geometry (d1 == d2, axes +-); here it would be silently inert"))
    if "mirror_tol_m" in m and not (isinstance(m["mirror_tol_m"], (int, float)) and 0 < m["mirror_tol_m"] <= 1e-15):
        raise ValueError(f"series {name}: y_gate.mesh.mirror_tol_m {m['mirror_tol_m']!r} must be in (0, 1e-15] m (design 6 A item 1)")
    sc = series["clot_override"]
    if kind == "gate" and sc.get("shape") != "none":
        raise ValueError(f"series {name}: clot_override.shape must be 'none' (no clot)")
    if kind == "wide":
        import y_plug
        if sc.get("shape") != y_plug.STADIUM_SHAPE:
            raise ValueError(f"series {name}: a wide series' clot_override.shape must be {y_plug.STADIUM_SHAPE!r} (got {sc.get('shape')!r})")
        inert = [k for k in sc if k not in y_plug.STADIUM_KEYS and not k.startswith("_")]
        if inert:
            raise ValueError(f"series {name}: clot_override holds {inert}, which the stadium never reads (silently inert); it reads exactly {list(y_plug.STADIUM_KEYS)}")
        y_plug.stadium_geometry({k: sc[k] for k in y_plug.STADIUM_KEYS if k in sc}, geo_s["D0_m"], geo["interface_width_m"],
                                y_plug.dict_anchors((CASE / m["blockMeshDict"]).read_text()))
        y_wide_series_refusal(name, series)
        if name in Y_MM_SERIES:
            y_mm_series_refusal(name, series)
    if kind == "plug":
        if sc.get("shape") != "occlusive plug":
            raise ValueError(f"series {name}: a plug series' clot_override.shape must be 'occlusive plug' (got {sc.get('shape')!r})")
        import y_plug
        inert = [k for k in sc if k not in y_plug.PLUG_KEYS and not k.startswith("_")]
        if inert:
            raise ValueError(f"series {name}: clot_override holds {inert}, which the occlusive plug never reads (silently inert); it reads exactly {list(y_plug.PLUG_KEYS)}")
        p = {k: sc[k] for k in y_plug.PLUG_KEYS if k in sc}
        y_plug.plug_geometry(p, geo_s["D0_m"], geo["interface_width_m"], y_plug.dict_anchors((CASE / m["blockMeshDict"]).read_text()))
        # endTime = k write intervals + a margin r (CE ruling, DECISIONS 2026-10-14 case-engineer 27): the k-th write (t = k wi) is a write time and the stop
        # threshold is endTime - dt/2 (Time::run), so r > dt_max/2 puts the stop strictly after the last write (no float tie); r <= 0.1 wi keeps it one step
        # group past it. The partial interval after the k-th write writes nothing (OF-13 writes only at write times and on a writeNow stop).
        wi_p, et_p, dtm = series["write_interval_s"], series["end_time_s"], series["max_delta_t_s"]
        k_p = math.floor(et_p / wi_p + 1e-9)
        r_p = et_p - k_p * wi_p
        if not et_p > 0 or k_p < 1 or not (0.5 * dtm < r_p <= 0.1 * wi_p):
            raise ValueError(f"series {name}: end_time_s {et_p} must be a whole number of write_interval_s {wi_p} plus a margin r with max_delta_t_s/2 = {0.5 * dtm:.3e} < r <= 0.1 write_interval_s "
                             f"(here {k_p} intervals and r = {r_p:.3e} s): a stop on a write time ties the last write with the stop threshold (CE ruling, DECISIONS 2026-10-14)")
    w = geo_s["widths_m"]
    if not (math.isclose(w[0], geo_s["D0_m"], rel_tol=1e-12) and math.isclose(w[1], geo_s["D0_m"] * geo_s["d1_over_D0"], rel_tol=1e-12)
            and math.isclose(w[2], geo_s["D0_m"] * geo_s["d2_over_D0"], rel_tol=1e-12)):
        raise ValueError(f"series {name}: geometry_sim.widths_m {w} are not D0, d1 x D0, d2 x D0 (pinned at the mesh values, red team 11 D)")
    ob = m["outlet_faces"]
    if ob["d1_y_positive"] + ob["d2_y_negative"] != m["patches"]["outlet"]:
        raise ValueError(f"series {name}: the outlet split {ob} does not add up to the outlet patch's {m['patches']['outlet']} faces")
    g5 = y_drive(y)
    want_u = g5["centreline_phys_m_s"] / g5["u_max_over_u_mean"] / g5["sim_to_phys_velocity"]
    if not math.isclose(want_u, g5["u_mean_sim_m_s"], rel_tol=1e-6):
        raise ValueError(f"series {name}: the drive's u_mean_sim_m_s {g5['u_mean_sim_m_s']} != centreline/1.5/(S_t/S_L) = {want_u!r}")
    if kind in ("plug", "wide"):
        return
    if symmetric and y["gate2"]["expected"] != 0.5:
        raise ValueError(f"series {name}: a symmetric geometry's gate 2 is the symmetry test: expected must be 0.5 (got {y['gate2']['expected']!r})")
    if "bias" in y["gate4"]:
        b = y["gate4"]["bias"]
        if not (isinstance(b, list) and len(b) == 3 and all(isinstance(v, (int, float)) and not isinstance(v, bool) and 0 < v < 0.01 for v in b)):
            raise ValueError(f"series {name}: gate4.bias {b!r} must be three per-section FV biases in (0, 0.01)")
    # ONE number, two readers: the end time, the write interval and the step-count schedule agree with the gate's own constants.
    g6 = y["gate6"]
    nu = series["nu_m2_s"]
    tau1 = geo_s["D0_m"] ** 2 / (math.pi ** 2 * nu)
    if not math.isclose(tau1, g6["tau1_s"], rel_tol=2e-4):
        raise ValueError(f"series {name}: gate6.tau1_s {g6['tau1_s']} != D0^2/(pi^2 nu) = {tau1:.6e}")
    # The write schedule (design rev. 2.2): writeControl runTime, writeInterval = tau1, endTime = 18 tau1 + a margin of 3 dt_est .. 0.1 tau1.
    # OF-13 Time.C L1196-1208 writes at the step whose t + dt/2 crosses k tau1 for ANY dt, so the 18th write always comes; the run stops at
    # endTime - dt/2, so endTime must be at least 18 tau1 + dt (3 dt_est here) for that write to happen before the stop.
    if "write_every_n_steps" in g6:
        raise ValueError(f"series {name}: gate6.write_every_n_steps was the rev. 2.1 step schedule (timeStep); rev. 2.2 writes at runTime tau1")
    if not math.isclose(series["write_interval_s"], g6["tau1_s"], rel_tol=1e-9):
        raise ValueError(f"series {name}: write_interval_s {series['write_interval_s']} != gate6.tau1_s {g6['tau1_s']} "
                         f"(design rev. 2.2: writeControl runTime, writeInterval tau1)")
    margin = series["end_time_s"] - g6["end_tau1"] * g6["tau1_s"]
    if not (3 * g6["dt_est_s"] <= margin <= 0.1 * g6["tau1_s"]):
        raise ValueError(f"series {name}: end_time_s {series['end_time_s']} is {margin:.4e} s past {g6['end_tau1']} tau1; it must be in "
                         f"[3 dt_est = {3 * g6['dt_est_s']:.4e}, 0.1 tau1 = {0.1 * g6['tau1_s']:.4e}] s (the 18th write must precede the stop at "
                         f"endTime - dt/2; a longer tail buys nothing)")


def y_gate_child_refusal(child: dict, series: dict) -> None:
    cid = child["child_id"]
    is_y = child["series"] in Y_GATE_SERIES
    if "write_every_n_steps" in child:
        raise ValueError(f"{cid}: write_every_n_steps is read by nothing (it was the Y gate's rev. 2.1 step schedule; rev. 2.2 writes at "
                         f"runTime tau1 from the series' write_interval_s)")
    if "role" in child and (not isinstance(child["role"], str) or not child["role"].strip()):
        raise ValueError(f"{cid}: role {child['role']!r} must be a non-empty string (child.json's `role`; it replaces the series question for this child only)")
    if "s26_smoke_arm" in child and not is_y:
        raise ValueError(f"{cid}: s26_smoke_arm is read only on a PLUG-series child ({', '.join(Y_PLUG_SERIES)}); here it would be "
                         f"silently inert")
    if not is_y:
        return
    y = series["y_gate"]
    if y_series_kind(y) == "wide":
        return y_wide_child_refusal(child, series)
    plug = y_series_kind(y) == "plug"
    # A Y child takes its flow from the series' pressure drive and its schedule from the series' write_interval_s and end_time_s. The ONE exception is a PLUG-series
    # restart-test child (design section 5 item 2): it carries the RT-1 step keys (write_every_step / stop_after_step, rt1_refusal) and its own backstop end_time_s.
    rt = plug and "stop_after_step" in child
    # S26 (solver-engineer 08b): the do-nothing child of a FLOW-GATE series carries stop_after_step and its backstop end_time_s
    # (s26_colab_check_refusal holds both); every other refusal below applies to it as to B79.
    dn = (not plug) and child.get(S26_CHECK_KEY) == "do_nothing"
    # S26 (research/designs/2026-10-17-S26-remove-redundant-elastic-dt-bounds.md section 5 B, arm 1): the smoke runs the PLUG
    # dictionaries "to 12 ms". A plug child that names s26_smoke_arm (full | half) is that arm: it carries its own end_time_s,
    # which must end inside the series' horizon on the series' write grid plus the series' margin rule. Any other Y child
    # naming s26_smoke_arm is refused (the key would be silently inert there).
    s26 = "s26_smoke_arm" in child
    if s26:
        if not plug:
            raise ValueError(f"{cid}: s26_smoke_arm is read only on a PLUG-series child ({', '.join(Y_PLUG_SERIES)}); here it would be "
                             f"silently inert")
        if rt:
            raise ValueError(f"{cid}: s26_smoke_arm and the restart-test keys do not combine (two schedules for one child)")
        if child["s26_smoke_arm"] not in ("full", "half"):
            raise ValueError(f"{cid}: s26_smoke_arm {child['s26_smoke_arm']!r} must be 'full' or 'half' (S26 section 5 B arm 1)")
        et = child.get("end_time_s")
        wi = float(series["write_interval_s"])
        dtm = float(child.get("max_delta_t_s", series["max_delta_t_s"]))
        if isinstance(et, bool) or not isinstance(et, (int, float)) or not 0.0 < float(et) < float(series["end_time_s"]):
            raise ValueError(f"{cid}: an S26 smoke arm names its own end_time_s inside (0, {series['end_time_s']}) s (the series' "
                             f"horizon); got {et!r}")
        n_w = math.floor(float(et) / wi + 1e-9)
        r = float(et) - n_w * wi
        if not (n_w >= 1 and 0.5 * dtm < r <= 0.1 * wi + 1e-15):
            raise ValueError(f"{cid}: end_time_s {et} must be a whole number of write_interval_s {wi} plus a margin r with "
                             f"max_delta_t_s/2 = {0.5 * dtm:.3e} < r <= 0.1 write_interval_s (the series' rule); r = {r:.4e}")
    if plug:
        import y_plug
        inert = [k for k in child.get("clot_override", {}) if k not in y_plug.PLUG_KEYS and not k.startswith("_")]
        if inert:
            raise ValueError(f"{cid}: clot_override holds {inert}, which the occlusive plug never reads (silently inert); it reads exactly {list(y_plug.PLUG_KEYS)}")
    refused = ["wall_shear_rate_1_s", "mean_velocity_m_s", "frame_interval_s", "frame_fields", "restart_from_child", "restart_index", "write_interval_s"]
    if dn:
        refused += ["write_every_step"]
    elif not rt:
        refused += ["write_every_step", "stop_after_step"] + ([] if s26 else ["end_time_s"])
    for key in refused:
        if key in child:
            raise ValueError(f"{cid}: {key} is not a Y-child key (the flow comes from the series' pressure drive, the schedule from the "
                             f"series' write_interval_s and end_time_s); here it would be silently inert or would override the pre-registration")
    if rt and "end_time_s" not in child:
        raise ValueError(f"{cid}: a Y restart-test child names its own end_time_s (the backstop)")
    wh = child.get("wall_budget_h")
    if isinstance(wh, bool) or not isinstance(wh, (int, float)) or not 0 < wh <= Y_WALL_BUDGET_MAX_H:
        raise ValueError(f"{cid}: a Y child needs wall_budget_h in (0, {Y_WALL_BUDGET_MAX_H:g}] h (the stopAtClockTime backstop inside one session, Y_WALL_BUDGET_MAX_H); got {wh!r}")


def y_plug_floors(child_id: str, g: dict, clot: dict, ext: dict | None, series: dict) -> dict:
    """The 'occlusive plug' branch of the clot shapes: its keys, its anchors against the pinned dictionary, and the floors that DO apply (the 3 eps gap floor is exempt at both walls,
    recorded). -> the plug block written to constant/yGate.json and child.json (the numbers in D0 and metres)."""
    import y_plug
    if ext is None or y_series_kind(ext) != "plug":
        raise ValueError(f"{child_id}: the 'occlusive plug' clot shape is drawn by scripts/y_gate/y_initialise.py on a Y mesh and is refused on every series but {', '.join(Y_PLUG_SERIES)} "
                         f"(the channel initialiser knows no such shape; here it would be silently inert)")
    D0, eps = ext["geometry_sim"]["D0_m"], g["interface_width_m"]
    p = {k: clot[k] for k in y_plug.PLUG_KEYS if k in clot}
    anchors = y_plug.dict_anchors((CASE / ext["mesh"]["blockMeshDict"]).read_text())
    geom = y_plug.plug_geometry(p, D0, eps, anchors)
    node, inlet_x = 0.0, -4.0                   # the inlet is 4 D0 upstream of the node (design section 1)
    if geom["rear_x_D0"] < inlet_x + 1.0:
        raise ValueError(f"{child_id}: the plug's rear x = {geom['rear_x_D0']:.4f} D0 lies within 1 D0 of the inlet (x = {inlet_x} D0)")
    if not geom["front_x_D0"] < geom["tip_D0"]:
        raise ValueError(f"{child_id}: the plug's front x = {geom['front_x_D0']:.4f} D0 is not upstream of the apex tip {geom['tip_D0']:.4f} D0")
    if not geom["blend_end_x_D0"] < geom["front_x_D0"]:
        raise ValueError(f"{child_id}: the blend (x_t {geom['xt_D0']:.4f} + {p['blend_eps']} eps = {geom['blend_end_x_D0']:.4f} D0) reaches the plug's front {geom['front_x_D0']:.4f} D0")
    # (rev. 2.2 A4: the rev. 2.1 'no straight seal' refusal is gone. The 75% plug's YS850 cap centre lies 0.059 D0 past the fillet tangent (seal_straight_arithmetic_D0 -0.059, recorded in
    # resolved_D0 as a fact), accepted by A1 and detected by FAIL 6, which reads the flux through the non-plug fraction of a parent section, not a tracked seal.)
    out = {k: clot[k] for k in y_plug.PLUG_KEYS if k in clot}
    out.update({"D0_m": D0, "interface_width_m": eps, "resolved_D0": geom, "exempt_from_3eps_gap_floor": True,
                "front_gap_interface_widths": p["gap_D0"] * D0 / eps, "overlap_at_wall_D0": p["width_parent_D0"] / 2 - 0.5})
    return out


# =====================================================================================================================================================
# THE WIDE CLOT (BATCH 86; design research/designs/2026-10-18-case-y-wide-clot-nofriction.md rev. 2 + amendment 2.1, APPROVED by Alireza 2026-10-19; docket
# research/investigations/20261018-2300-case-y-wide-clot-nofriction/ numerics 02 and 05, physics 04). One series (Y_WIDE_SERIES), kind `wide`: the f = 1 YS794 mesh
# (constant/yGate/na21_*), a stadium clot 2 D0 long whose width comes from the FLUID-ROW rule (>= 3 rows with q > 0.5 to each wall, MEASURED on the generated q), the PRESSURE
# drive (inlet p fixedValue p_in PER CHILD, outlets p 0, U zeroGradient at the inlet and the outlets), and per-child write schedules whose every interval is a multiple of
# dtMax and at least 20 dtMax (adjustable_interval_refusal): NO write object may lock dt. It replaces BATCH 85's `saddle` kind (the flow-inlet S26.1 smoke), whose four write
# objects gateFineEarly / gateCoarse / gateFineLate / fullFineLate had intervals of 1, 2 and 10 dtMax (OI-90a); those children are retired and reproduce from release cc301b39.
# Everything below is read by the generator or refused (no silently inert key): y_gate.wide holds exactly WIDE_BLOCK_KEYS.
# =====================================================================================================================================================
WIDE_BLOCK_KEYS = ("outlet_planes", "write_sets", "fluid_rows_floor", "output")
WIDE_PLANE_KEYS = ("s_over_D0", "n_faces", "include")
WIDE_SET_NAMES = ("movie", "be")
WIDE_OUTPUT_KEYS = ("ref_cells", "movie_bytes", "movie_upper_bytes", "be_bytes", "full_bytes", "log_bytes_per_step", "fo_dat_bytes_per_step", "child_cap_gib", "batch_cap_gib")
WIDE_PRICE_KEYS = ("steps_upper", "clock_stop_sets")
# output.full_bytes_bound_ratio: the full write priced at a digit-density upper bound (24 B per component, uniform fields uniform: 146.5 MB against the measured 104.6 MB; verification 14 A2 of
# 20261018-2300-case-y-wide-clot-nofriction). REQUIRED for the Y_MM series, where the full writes are the largest term; absent (priced at the measured size) for the older wide series, whose
# priced bytes are written into their child.json and are not to move.
WIDE_OUTPUT_BOUND_KEY = "full_bytes_bound_ratio"
WIDE_OUTPUT_BOUND_RATIO = 146.5 / 104.6
# child.child_cap_gib: a per-child cap above the series' output.child_cap_gib, read ONLY for the Y_MM lt child (DECISIONS D3, 2026-11-09: MM_LT writes 3.642 GiB at the 24 B per component bound,
# the cadence is kept and the cap is raised for that child alone); never above Y_MM_LT_CAP_GIB; the series cap (3.0, L3164) and the batch cap (8.0) are not touched.
WIDE_CHILD_CAP_KEY = "child_cap_gib"
# the lt child's ceiling per series: y_mm 4.0 (DECISIONS D3 of 2026-11-09); y_mca 4.4 (design 2026-11-12 Amendment 1.1: MCA_S29's 44 frames, 4.321 GiB on the write plan).
# BATCH 111 (docket research/investigations/20261210-1008-he-three-outcomes/, 56-build.md section 3): y_mca 8.0 = the launch cap OUTPUT_BUDGET_GB (y_wide_launch_refusal), up from 4.5: a run to 0.1694 s sim on R13's schedule (154 movie frames of 33.5 MB at the 24 B bound, 7 full writes) prices at 5-7 GiB; each BATCH 111 launch runs ONE child
# so the launch cap still holds it. A child that names no child_cap_gib keeps the series' own cap, so no existing child moves.
Y_MM_LT_CAP_GIB = {"y_mm": 4.0, "y_mca": 8.0, "y_mcu": 4.45, "y_mca_2h": 8.0}    # y_mca 4.5 (S44, W86_FS: the 4.321 GiB write plan plus thetaNetRef in the 43 movie frames priced at 24 B a cell, 4.453 GiB; the 4.4 of design 2026-11-12 Amendment 1.1 is exceeded by 0.053); y_mcu: 4.45 (design 2026-11-12-case-y-mcu Amendment 2.1: MCU_S29's 44 frames price at 4.401 GiB on 142,860 cells, 0.001 over y_mca's 4.4)
WIDE_MOVIE_REQUIRED = ("q", "thetaC", "thetaH", "Vs", "U", "p", "clotDrag", "poroPerm", "Gfield")      # design section 6: the renderer's set (+ Gfield) and the scorer's
WIDE_ZONE_FLUX_OBJECTS = ("outletFlux1", "outletFlux2")                                                  # surfaceFieldValue orientedSum(phi) on the plane faceZone of daughter 1 / 2
# The 55 field files the solver writes (the B84/B85 full write); a write set naming anything else would be silently empty (writeObjects autoWrite writes only what the solver writes).
# S33 F3: the derived bulk content is written as NPbulk (it was NP, which collides with nP on a case-insensitive disk).
WIDE_SOLVER_FIELDS = ("Dg", "Gcfield", "Gfield", "H", "NPbulk", "U", "Us", "Vn", "Vs", "Wp", "adhesionEnhancement", "adhesionSpeed", "adhesionSpeedEff", "be", "bondHold", "clotDrag",
                      "clotPenalty", "deltaTheta", "e", "epsP", "interfaceDelta", "nP", "p", "pendingAxis", "pendingB", "pendingPressure", "pendingStretch", "phaseGradient",
                      "phaseNormal", "phi", "phiFluidOwn", "phiSkel", "phiSkelOwn", "plateletLossCoeff", "poroPerm", "q", "released", "ruptured", "shearPa", "shearRate", "shell",
                      "sigmaElastic", "skelElasticForce", "skelPressForce", "thetaBroken", "thetaC", "thetaH", "thetaIntact", "thetaNetRef", "thetaNetRefIntact", "thetaPending",
                      "thetaPendingB", "thetaPendingP", "thetaTaut", "w")
WIDE_WINDOW_SLACK_S = 1e-9        # added to a window's endTime: OF-13 timeControl::active() is `t <= endTime`, and t lands on a mark only to rounding error
# THE INTERVAL RULE (numerics 05 change 5; OI-90a by construction). An adjustableRunTime object pulls dt onto its grid (Time.C L70-96), so an interval of j dtMax with j < ~20 holds dt below
# its natural value for the whole run (BATCH 85: shares of locked steps 1.000 / 0.985 / 0.359). Every interval must therefore be >= 20 dtMax and an integer multiple of dtMax (+-1e-9 s), and
# every window edge must lie on its own grid.
INTERVAL_MIN_STEPS = 20
INTERVAL_TOL_S = 1e-9
GIB = 2.0 ** 30


def _win_end(x: float) -> float:
    """A window's endTime: the mark plus WIDE_WINDOW_SLACK_S, rounded to 1e-12 so that the 16-digit text written to the controlDict parses back to the same double."""
    return round(x + WIDE_WINDOW_SLACK_S, 12)


def _is_number(v) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def adjustable_interval_refusal(who: str, dtmax: float, objects) -> None:
    """The interval rule. `objects` = [(name, interval_s, (window edge s, ...))], every adjustableRunTime object of ONE controlDict (the main writer and each function object).
    REFUSES an interval below INTERVAL_MIN_STEPS x dtMax, an interval that is not an integer multiple of dtMax (+-INTERVAL_TOL_S), and a window edge that is not an integer multiple of
    the object's own interval. 19 dtMax is refused, 20 dtMax accepted (tests/negatives in the BATCH 86 case-engineer report)."""
    if not (_is_number(dtmax) and dtmax > 0):
        raise ValueError(f"{who}: max_delta_t_s {dtmax!r} must be a positive number (the interval rule is stated in dtMax)")
    for name, interval, edges in objects:
        if not (_is_number(interval) and interval > 0):
            raise ValueError(f"{who}: {name} interval {interval!r} must be a positive number")
        if interval < INTERVAL_MIN_STEPS * dtmax - INTERVAL_TOL_S:
            raise ValueError(f"{who}: {name} writes every {interval!r} s = {interval / dtmax:.3f} dtMax ({dtmax!r} s), below the {INTERVAL_MIN_STEPS} dtMax = {INTERVAL_MIN_STEPS * dtmax!r} s floor: "
                             f"an adjustableRunTime interval that short pulls dt onto its grid for the whole run (the write lock, OI-90a)")
        k = round(interval / dtmax)
        if abs(interval - k * dtmax) > INTERVAL_TOL_S:
            raise ValueError(f"{who}: {name} interval {interval!r} s is not an integer multiple of dtMax {dtmax!r} s (nearest {k} dtMax = {k * dtmax!r} s, off by {abs(interval - k * dtmax):.3e} s)")
        for e in edges:
            j = round(e / interval)
            if abs(e - j * interval) > INTERVAL_TOL_S:
                raise ValueError(f"{who}: {name} window edge {e!r} s is off its own grid (interval {interval!r} s; nearest mark {j * interval!r} s, off by {abs(e - j * interval):.3e} s)")


def _brace_end(text: str, open_idx: int) -> int:
    """The index of the `}` that closes the `{` at open_idx."""
    depth = 0
    for i in range(open_idx, len(text)):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return i
    raise ValueError("unbalanced braces in the dictionary")


def controldict_function_blocks(text: str) -> dict:
    """{name: body} of the top-level function objects of a comment-stripped controlDict (a nested dictionary such as a faceZone stays inside its object's body)."""
    i = text.find("functions")
    if i < 0:
        return {}
    j = text.index("{", i)
    body = text[j + 1:_brace_end(text, j)]
    out, pos = {}, 0
    while True:
        m = re.compile(r"\s*(\w+)\s*\{").match(body, pos)
        if m is None:
            break
        end = _brace_end(body, m.end() - 1)
        if m.group(1) in out:
            raise ValueError(f"controlDict: function object {m.group(1)} is declared twice")
        out[m.group(1)] = body[m.end():end]
        pos = end + 1
    if body[pos:].strip():
        raise ValueError(f"controlDict: unparsed text in the functions block: {body[pos:].strip()[:80]!r}")
    return out


def controldict_interval_refusal(text: str, who: str, dtmax: float) -> list:
    """The interval rule applied to the WRITTEN controlDict (comment-stripped `text`): the main writer when it is adjustableRunTime, and every function object that is, with its
    startTime and endTime (less the window slack) as the edges. -> the objects checked [(name, interval, edges)]."""
    top = text.split("functions", 1)[0]
    objs = []
    wc = re.findall(r"(?m)^\s*writeControl\s+([^;\s]+)\s*;", top)
    wi = re.findall(r"(?m)^\s*writeInterval\s+([^;\s]+)\s*;", top)
    if len(wc) != 1 or len(wi) != 1:
        raise ValueError(f"{who}: controlDict holds writeControl {wc!r} and writeInterval {wi!r}; exactly one of each is required")
    if wc[0] == "adjustableRunTime":
        objs.append(("main writer writeInterval", float(wi[0]), ()))
    for name, body in controldict_function_blocks(text).items():
        c = re.search(r"\bwriteControl\s+([^;\s]+)\s*;", body)
        if c is None or c.group(1) != "adjustableRunTime":
            continue
        iv = re.search(r"\bwriteInterval\s+([^;\s]+)\s*;", body)
        if iv is None:
            raise ValueError(f"{who}: function object {name} is adjustableRunTime without a writeInterval")
        st, en = re.search(r"\bstartTime\s+([^;\s]+)\s*;", body), re.search(r"\bendTime\s+([^;\s]+)\s*;", body)
        edges = ((float(st.group(1)),) if st else ()) + ((round(float(en.group(1)) - WIDE_WINDOW_SLACK_S, 12),) if en else ())
        objs.append((name, float(iv.group(1)), edges))
    adjustable_interval_refusal(who, dtmax, objs)
    return objs


# R3 + R5 (CE rulings, DECISIONS 2026-10-19): the interval rule applies to EVERY child of EVERY series EXCEPT this CLOSED, CONTENT-PINNED set of legacy children. A global refusal refused 44 of the
# pre-existing non-Y adaptive children (throat_free_shell 31, xu2017_fig5 5, s25_5a 4, throat_embolus 4: the ids whose WRITTEN controlDict the rule refuses, derived by running the rule on all 70
# generated controlDicts with no exemption); their finished records are not wrong (the write lock only makes dt SMALLER than the bounds, which voids dt-comparison tests and costs wall time), so
# they stay unchanged. The 7 RT-1 restart-pair children (RT_5a_A/B, B78_RT_5a_A/B, S26_RT_5a_A/B/INJ) write no adjustableRunTime object, need no exemption and are NOT listed.
# The exemption covers ONLY the exact historical configuration: each id is pinned to the sha256 of its WRITTEN controlDict bytes (interval_rule_child_refusal), so an id re-used with an edited
# dictionary is refused, naming the id. The count and the sha256 of the canonical map ({id: sha}, json, sorted keys, compact separators) are pinned too (interval_legacy_pin_refusal, first in
# main): an id added, taken away or renamed, or a pin edited, REFUSES. The list is minimal by construction: a pinned id whose written dictionary the rule would accept is refused as a stale
# entry. A new child under any other id, in any kind or series, is guarded; a copy of a legacy child under a new id is guarded. Retiring the 44 later is housekeeping, left to Alireza.
# RETIRED 2026-11-25 (active-set retirement, design 2026-11-25-active-set-release.md): the 44 legacy children are not in the active controls, so the exemption table is EMPTY. Their pins (and the old count 44 and
# sha 51abe88f...) are in cases/AM2020_planar_mural_detachment/archive/retiredChildren.json, key interval_legacy_pins; `retire_children.py revive` of one of them needs its pin put back here, with the closed-set sha below
# recomputed (interval_legacy_map_sha), in the same edit. The count is len(map); the CLOSURE is the sha: any entry added makes it differ, and interval_legacy_pin_refusal refuses.
INTERVAL_LEGACY_CONTROLDICT_SHA256: dict = {}
INTERVAL_LEGACY_COUNT = len(INTERVAL_LEGACY_CONTROLDICT_SHA256)
INTERVAL_LEGACY_MAP_SHA256 = "44136fa355b3678a1146ad16f7e8649e94fb4fc21fe77e8310c060f61caaff8a"      # sha256 of the canonical json of {}
# R5's per-child refusals (a pinned id whose written bytes changed; a stale entry) are DEFERRED to the end of main, after
# every pre-existing controls check. A negative that edits a pinned legacy child's run control was written for an older
# check (the FSF parent check, for one), and it must still be refused by THAT check, not by the pin. Cleared at main's start.
R5_DEFERRED: list = []


def interval_legacy_map_sha(pins: dict) -> str:
    """sha256 of the canonical json of the {id: controlDict sha256} map (sorted keys, compact separators)."""
    import hashlib
    return hashlib.sha256(json.dumps(pins, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def interval_legacy_pin_refusal(pins=None, count: int = INTERVAL_LEGACY_COUNT, sha: str = INTERVAL_LEGACY_MAP_SHA256, child_ids=None) -> None:
    """The legacy map is closed: exactly `count` ids, each a non-empty string mapped to a 64-hex sha256, whose canonical-json sha256 is `sha`. REFUSES any other map (a 45th id, a missing id, a renamed
    id, an edited pin). `child_ids`, when given, are the ids of the controls children: a pinned id that is not one of them is named and refused."""
    pins = INTERVAL_LEGACY_CONTROLDICT_SHA256 if pins is None else pins
    for i, s in pins.items():
        if not (isinstance(i, str) and i):
            raise ValueError(f"INTERVAL_LEGACY_CONTROLDICT_SHA256 holds a non-string or empty id {i!r}")
        if not (isinstance(s, str) and re.fullmatch(r"[0-9a-f]{64}", s)):
            raise ValueError(f"INTERVAL_LEGACY_CONTROLDICT_SHA256[{i!r}] is not a lowercase sha256 hex digest: {s!r}")
    if child_ids is not None:
        missing = sorted(set(pins) - set(child_ids))
        if missing:
            raise ValueError(f"INTERVAL_LEGACY_CONTROLDICT_SHA256 pins {missing}, which {'is' if len(missing) == 1 else 'are'} not a child of the controls: the exemption may not name an id that does not exist")
    if len(pins) != count:
        raise ValueError(f"INTERVAL_LEGACY_CONTROLDICT_SHA256 holds {len(pins)} ids, the closed set of the CE ruling R5 holds exactly {count}: the interval rule's exemption may not grow or shrink "
                         f"(an id that writes no adjustableRunTime object needs no entry)")
    got = interval_legacy_map_sha(pins)
    if got != sha:
        raise ValueError(f"INTERVAL_LEGACY_CONTROLDICT_SHA256 canonical map sha256 {got} != the pinned {sha} (the CE ruling R5: an id was renamed or a pin edited; the set is closed)")


def interval_rule_child_refusal(control: Path, child_id: str, dtmax) -> None:
    """The interval rule (adjustable_interval_refusal) applied to the WRITTEN controlDict of any child, with ONE exemption: a child in INTERVAL_LEGACY_CONTROLDICT_SHA256 whose written controlDict
    bytes hash to its pin. A pinned id whose dictionary hash differs is refused (the exemption is the historical bytes, not the id); a pinned id with matching bytes that the rule would ACCEPT is refused
    as a stale entry (minimality). A controlDict with no adjustableRunTime object writes no interval that could pull dt, so it passes (the Y gate/plug children write at runTime). A child with an
    adjustableRunTime object and no dtMax is refused: the rule cannot be evaluated."""
    import hashlib
    text = re.sub(r"//[^\n]*", "", re.sub(r"/\*.*?\*/", "", control.read_text(), flags=re.S))
    if child_id in INTERVAL_LEGACY_CONTROLDICT_SHA256:
        got = hashlib.sha256(control.read_bytes()).hexdigest()
        if got != INTERVAL_LEGACY_CONTROLDICT_SHA256[child_id]:
            R5_DEFERRED.append(f"{child_id}: the written controlDict sha256 {got} != the pinned {INTERVAL_LEGACY_CONTROLDICT_SHA256[child_id]}: the legacy exemption covers only the exact historical "
                               f"dictionary (CE ruling R5), and this child's dictionary changed; give it a new id and the 20 dtMax interval rule, or restore the dictionary")
            return
        if re.search(r"\badjustableRunTime\b", text):
            if dtmax is None:
                raise ValueError(f"{child_id}: the controlDict writes at adjustableRunTime but the child and its series name no max_delta_t_s: the 20 dtMax interval rule cannot be evaluated")
            try:
                controldict_interval_refusal(text, child_id, float(dtmax))
            except ValueError:
                return
        raise ValueError(f"{child_id}: pinned in INTERVAL_LEGACY_CONTROLDICT_SHA256 but its written controlDict passes the interval rule (or writes no adjustableRunTime object): a stale entry, remove it "
                         f"(the CE ruling R5 keeps the set minimal)")
    if not re.search(r"\badjustableRunTime\b", text):
        return
    if dtmax is None:
        raise ValueError(f"{child_id}: the controlDict writes at adjustableRunTime but the child and its series name no max_delta_t_s: the 20 dtMax interval rule cannot be evaluated")
    controldict_interval_refusal(text, child_id, float(dtmax))


_WIDE_REPLICA: dict = {}


def y_wide_replica(ext: dict) -> tuple:
    """(cell centres, quads, points, wall segments) of the pinned f = 1 mesh replica, read once (stdlib .npy reader)."""
    import y_plug
    m = ext["mesh"]
    key = m["cells_ref"]
    if key not in _WIDE_REPLICA:
        rows = y_plug.read_npy_2d(CASE / m["cells_ref"])
        _WIDE_REPLICA[key] = (rows, y_plug.read_npy_2d(CASE / m["quads_ref"]), y_plug.read_npy_2d(CASE / m["points_ref"]), y_plug.read_npy_2d(CASE / m["wall_ref"]))
    return _WIDE_REPLICA[key]


def y_wide_planes(ext: dict) -> list:
    """The two outlet-plane specs [{name, flux_object, point (x, y, z=0) m, normal (nx, ny, 0), include}] : the plane through s x D0 along each daughter axis, normal to that axis."""
    gs, op = ext["geometry_sim"], ext["wide"]["outlet_planes"]
    out = []
    for i, key in ((1, "d1"), (2, "d2")):
        ang = math.radians(gs["axes_deg"][key])
        a = (math.cos(ang), math.sin(ang))
        s = op["s_over_D0"] * gs["D0_m"]
        out.append({"name": f"planeD{i}", "flux_object": WIDE_ZONE_FLUX_OBJECTS[i - 1], "point": (gs["node_m"][0] + s * a[0], gs["node_m"][1] + s * a[1], 0.0),
                    "normal": (a[0], a[1], 0.0), "include": op["include"]})
    return out


def y_wide_plane_counts(ext: dict) -> list:
    """The faces each plane zone selects on the replica (y_plug.plane_faces_replica), one entry per daughter."""
    import y_plug
    cells, quads, pts, _wall = y_wide_replica(ext)
    centres = [(r[0], r[1]) for r in cells]
    return [dict(y_plug.plane_faces_replica(centres, quads, pts, p["point"][:2], p["normal"][:2], p["include"]), name=p["name"]) for p in y_wide_planes(ext)]


def y_wide_series_refusal(name: str, series: dict) -> None:
    """The y_gate.wide block of the wide series, and the series keys that go with it. Every key is read below or here (the exact key sets are enforced)."""
    y = series["y_gate"]
    wb = y["wide"]
    keys = sorted(k for k in wb if not k.startswith("_"))
    if keys != sorted(WIDE_BLOCK_KEYS):
        raise ValueError(f"series {name}: y_gate.wide holds {keys}, it must hold exactly {sorted(WIDE_BLOCK_KEYS)} (an extra key would be silently inert, a missing one has no default)")
    if "inlet_pressure_m2_s2" in series:
        raise ValueError(f"series {name}: inlet_pressure_m2_s2 belongs to each CHILD (the pair differs ONLY in the drive); at series level it would be a silent default for a child that forgot it")
    gs = y["geometry_sim"]
    op = wb["outlet_planes"]
    got = sorted(k for k in op if not k.startswith("_"))
    if got != sorted(WIDE_PLANE_KEYS):
        raise ValueError(f"series {name}: y_gate.wide.outlet_planes holds {got}, it must hold exactly {sorted(WIDE_PLANE_KEYS)}")
    if not _is_number(op["s_over_D0"]) or not 1.0 < op["s_over_D0"] < 3.9:
        raise ValueError(f"series {name}: outlet_planes.s_over_D0 {op['s_over_D0']!r} must lie in (1, 3.9) D0 (each daughter is 4 D0 long and the plane needs cells on both sides)")
    if op["include"] not in ("all", "closest"):
        raise ValueError(f"series {name}: outlet_planes.include {op['include']!r} must be 'all' or 'closest' (plane_zoneGenerator.H)")
    # one number for equal daughters, or [d1, d2] for unequal ones (design 2026-11-12-case-y-mcu: 88 / 58 across)
    want_n = op["n_faces"] if isinstance(op["n_faces"], list) else [op["n_faces"], op["n_faces"]]
    if len(want_n) != 2 or not all(_plain_int(n) for n in want_n) or want_n != list(gs["N"][1:]):
        raise ValueError(f"series {name}: outlet_planes.n_faces {op['n_faces']!r} must be the cells across each daughter {gs['N'][1:]} (one cross-section of the 1-cell-deep mesh)")
    for c, n in zip(y_wide_plane_counts(y), want_n):
        if c["n_faces"] != n:
            raise ValueError(f"series {name}: the plane zone of daughter {c['name']} selects {c['n_faces']} faces on the replica ({c['n_faces_all']} before 'include', {c['n_regions']} regions), "
                             f"not outlet_planes.n_faces = {n}")
    ws = wb["write_sets"]
    got = sorted(k for k in ws if not k.startswith("_"))
    if got != sorted(WIDE_SET_NAMES):
        raise ValueError(f"series {name}: y_gate.wide.write_sets holds {got}, it must hold exactly {sorted(WIDE_SET_NAMES)}")
    for sname in WIDE_SET_NAMES:
        fl = ws[sname]
        if (not isinstance(fl, list) or not fl or len(set(fl)) != len(fl) or any(not isinstance(f, str) or not re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", f) for f in fl)):
            raise ValueError(f"series {name}: write_sets.{sname} must be a non-empty list of distinct plain field names (regex-free: writeObjects reads them as patterns)")
        bad = [f for f in fl if f not in WIDE_SOLVER_FIELDS]
        if bad:
            raise ValueError(f"series {name}: write_sets.{sname} names {bad}, which the solver never writes (a silently empty write)")
    missing = [f for f in WIDE_MOVIE_REQUIRED if f not in ws["movie"]]
    if missing:
        raise ValueError(f"series {name}: write_sets.movie lacks {missing}: the movie set is exactly what the renderer and the scorer open at every frame (design section 6)")
    if "be" not in ws["be"]:
        raise ValueError(f"series {name}: write_sets.be must contain the field be (lambda_1 is read from it)")
    fl = wb["fluid_rows_floor"]
    if not _plain_int(fl) or fl < y_plug_floor_rows():
        raise ValueError(f"series {name}: y_gate.wide.fluid_rows_floor {fl!r} must be an integer >= {y_plug_floor_rows()} (Alireza 2026-10-18/19: about 3 cells of fluid to each wall)")
    out = wb["output"]
    got = sorted(k for k in out if not k.startswith("_") and k != WIDE_OUTPUT_BOUND_KEY)
    if got != sorted(WIDE_OUTPUT_KEYS):
        raise ValueError(f"series {name}: y_gate.wide.output holds {got}, it must hold exactly {sorted(WIDE_OUTPUT_KEYS)}")
    for k in WIDE_OUTPUT_KEYS:
        if not _is_number(out[k]) or not out[k] > 0:
            raise ValueError(f"series {name}: y_gate.wide.output.{k} {out[k]!r} must be a positive number")
    if name in Y_MM_SERIES and WIDE_OUTPUT_BOUND_KEY not in out:
        raise ValueError(f"series {name}: y_gate.wide.output.{WIDE_OUTPUT_BOUND_KEY} is required (the full writes are priced at the upper bound {WIDE_OUTPUT_BOUND_RATIO}, verification 14 A2: 146.5 / 104.6)")
    if WIDE_OUTPUT_BOUND_KEY in out and (not _is_number(out[WIDE_OUTPUT_BOUND_KEY]) or abs(out[WIDE_OUTPUT_BOUND_KEY] - WIDE_OUTPUT_BOUND_RATIO) > 1e-9):
        raise ValueError(f"series {name}: output.{WIDE_OUTPUT_BOUND_KEY} {out[WIDE_OUTPUT_BOUND_KEY]!r} must be 146.5 / 104.6 = {WIDE_OUTPUT_BOUND_RATIO!r} (verification 14 A2: 24 B per component, uniform fields uniform)")
    if out["child_cap_gib"] > 3.0 + 1e-12 or out["batch_cap_gib"] > 8.0 + 1e-12:   # rev. 2.2: 3.0 per child (was 2.5)
        raise ValueError(f"series {name}: output caps {out['child_cap_gib']!r} / {out['batch_cap_gib']!r} GiB exceed the CE's 3.0 per child (rev. 2.2) and 8 per batch")
    if out["movie_upper_bytes"] < out["movie_bytes"]:
        raise ValueError(f"series {name}: output.movie_upper_bytes {out['movie_upper_bytes']!r} is below the measured movie_bytes {out['movie_bytes']!r}")
    if out["ref_cells"] != y["mesh"]["counts"]["nCells"]:
        raise ValueError(f"series {name}: output.ref_cells {out['ref_cells']!r} != the mesh's {y['mesh']['counts']['nCells']} cells (the sizes were measured on this mesh)")
    dtm, wi, et = series["max_delta_t_s"], series["write_interval_s"], series["end_time_s"]
    adjustable_interval_refusal(f"series {name}", dtm, [("series write_interval_s", wi, ())])
    if not (_is_number(et) and et > 0):
        raise ValueError(f"series {name}: end_time_s {et!r} must be a positive number (the horizon no child may pass)")
    # the arithmetic form of the row rule (numerics 02): the closer contour gap must exceed 2.5 wall-normal cells, i.e. leave room for three centres at (k + 1/2) dn
    import y_plug
    sc = series["clot_override"]
    p = {k: sc[k] for k in y_plug.STADIUM_KEYS if k in sc}
    dn = gs["D0_m"] / gs["N"][0]
    closer = (0.5 - 0.5 * p["width_D0"] - p["shift_D0"]) * gs["D0_m"]
    if closer <= (fl - 0.5) * dn:
        raise ValueError(f"series {name}: the clot's closer contour gap {closer:.4e} m = {closer / dn:.3f} wall-normal cells ({dn:.4e} m) leaves no room for {fl} fluid rows "
                         f"(needs more than {fl - 0.5:g} cells; arithmetic form of the row rule)")


def y_plug_floor_rows() -> int:
    import y_plug
    return y_plug.FLUID_ROWS_FLOOR


def y_wide_windows(child: dict) -> dict:
    """child.write_schedule as {set: [(from_s, to_s, interval_s), ...]}, in order. Shape only (the rules are y_wide_child_refusal's)."""
    ws = child["write_schedule"]
    return {k: [tuple(w) for w in v] for k, v in ws.items() if not k.startswith("_")}


def y_wide_marks(windows, end_time: float) -> set:
    """The instants a set of windows writes at, up to end_time (rounded to 1e-9 s). A window that starts after 0 writes at its start (executionIndex -1, timeControl.C L143-147) and then every interval; a
    window that starts at 0 writes first at one interval."""
    s = set()
    for a, b, iv in windows:
        k = 1 if a == 0 else 0
        while a + k * iv <= min(b, end_time) + 1e-9:
            s.add(round(a + k * iv, 9))
            k += 1
    return s


def _wide_child_cap(child: dict, o: dict) -> float:
    """The child's per-child cap in GiB: its own child_cap_gib (the Y_MM lt child only, y_mm_child_refusal) else the series' output.child_cap_gib."""
    return child.get(WIDE_CHILD_CAP_KEY, o["child_cap_gib"])


def _wide_bytes(o: dict, s: float, n_be: int, n_full: int, n_movie: int, fixed: float, extra_up: float = 0.0, extra_me: float = 0.0) -> tuple:
    """(upper, measured) bytes of a wide child. The upper price takes the movie at movie_upper_bytes and, where the series carries output.full_bytes_bound_ratio, every full write (main writes and
    clock-stop restart sets) at full_bytes x that ratio; the measured price is the returned run's own sizes."""
    r = o.get(WIDE_OUTPUT_BOUND_KEY, 1.0)
    base = n_be * o["be_bytes"] * s + fixed
    return (base + n_full * o["full_bytes"] * r * s + n_movie * (o["movie_upper_bytes"] * s + extra_up),
            base + n_full * o["full_bytes"] * s + n_movie * (o["movie_bytes"] * s + extra_me))


def y_wide_price(child: dict, series: dict, cells: int) -> dict:
    """What one wide child writes (the returned bytes if it survives), priced on a returned run of the same mesh (the B85 S1 tar: movie 15.27 MB, be 6.68 MB, full 104.6 MB, log 25.5 KB/step,
    function-object .dat 8 x 52 B/step; numerics 05 section 3): the main writes (every write_interval_s, plus the end write), the movie and be marks that do not coincide with a main write,
    the clock-stop restart sets (price_basis.clock_stop_sets full writes) and the log. A DRY child (stop_after_step) writes its stop's full write and the marks reached within
    stop_after_step x dtMax. -> a breakdown; `bytes` uses the UPPER sizes (the movie at 24 B/cell per scalar and, where the series carries output.full_bytes_bound_ratio, the full writes at that bound), `bytes_measured` the measured ones."""
    o = series["y_gate"]["wide"]["output"]
    s = cells / o["ref_cells"]
    dtm = float(child.get("max_delta_t_s", series["max_delta_t_s"]))
    wi = float(child.get("write_interval_s", series["write_interval_s"]))
    dry = "stop_after_step" in child
    win = y_wide_windows(child)
    if child.get(RESTART_KIND_KEY) == "fixed_dt":
        return fixed_dt_price(child, series, cells, o)
    if "restart_source_child" in child and child.get(RESTART_KIND_KEY) not in (CONTINUATION_KIND, BC_CHANGE_KIND, TEAR_LAYER_RESTART_KIND):
        # S28 R5, a restart probe: it runs restart_probe_steps steps from a restart time the generator does not know, so it is priced on an UPPER bound: a span of steps x dtMax holds at most
        # ceil(span / interval) + 1 marks of a window set (and of the main writer), plus the restart write copied into the case (it rides in the case-after-run tarball: one full set).
        steps = int(child.get("restart_probe_steps", RESTART_PROBE_MIN_STEPS))      # a missing key is restart_probe_refusal's to name ("go together"); a placeholder prices it here
        span = steps * dtm
        marks = lambda iv: math.ceil(span / iv - 1e-12) + 1
        n_mv, n_bw = marks(min(w[2] for w in win["movie"])), marks(min(w[2] for w in win["be"])) if "be" in win else 0
        n_full, sets = marks(wi), 1
        fixed = steps * (o["log_bytes_per_step"] + o["fo_dat_bytes_per_step"])
        ex_up, ex_me = probe_arm_extra_bytes(child, cells, o)      # probe_arm: the extra movie fields of every movie write (0 for any other probe)
        b_up, b_me = _wide_bytes(o, s, n_bw, n_full + sets, n_mv, fixed, ex_up, ex_me)
        return {"cells": cells, "steps": steps, "n_movie_writes": n_mv, "n_be_writes": n_bw, "n_full_writes": n_full, "clock_stop_sets": sets,
                "log_and_dat_bytes": fixed, "bytes": b_up, "gib": b_up / GIB, "bytes_measured": b_me, "gib_measured": b_me / GIB, "child_cap_gib": _wide_child_cap(child, o),
                **({"movie_extra_bytes_upper_per_write": ex_up, "movie_extra_bytes_measured_per_write": ex_me} if ex_up else {})}
    if dry:
        steps, end_eff, sets = int(child["stop_after_step"]), int(child["stop_after_step"]) * dtm, 0
    else:
        steps, end_eff, sets = int(child["price_basis"]["steps_upper"]), float(child["end_time_s"]), int(child["price_basis"]["clock_stop_sets"])
    fulls = y_wide_marks([(0.0, end_eff, wi)], end_eff) | {round(end_eff, 9)}
    mv = y_wide_marks(win.get("movie", []), end_eff) - fulls
    bw = y_wide_marks(win.get("be", []), end_eff) - fulls
    copy_sets = 0
    if CLOCK_STOP_KEY in child or (child.get(RESTART_KIND_KEY) in (CONTINUATION_KIND, BC_CHANGE_KIND, TEAR_LAYER_RESTART_KIND) and "start_time_s" in (child.get("price_basis") or {})):
        # BATCH 105 (design sec. 4 item 7): a continuation of a clock stop writes only what lies after the stop write, plus that write copied into the case (it rides in the tarball: one full set); priced from t = 0 it was 2.5 GiB for about 0.6 GB
        t0 = float(child["price_basis"]["start_time_s"])
        later = lambda marks: {t for t in marks if t > t0 + 1e-9}
        fulls, mv, bw, copy_sets = later(fulls), later(mv) - later(fulls), later(bw) - later(fulls), 1
    fixed = steps * (o["log_bytes_per_step"] + o["fo_dat_bytes_per_step"])
    ex_up, ex_me = probe_arm_extra_bytes(child, cells, o)      # S44: a cold-start child's movie_extra_fields, at every movie write (0 for a child without the key)
    b_up, b_me = _wide_bytes(o, s, len(bw), len(fulls) + sets + copy_sets, len(mv), fixed, ex_up, ex_me)
    return {"cells": cells, "steps": steps, "n_movie_writes": len(mv), "n_be_writes": len(bw), "n_full_writes": len(fulls), "clock_stop_sets": sets,
            "log_and_dat_bytes": fixed, "bytes": b_up, "gib": b_up / GIB, "bytes_measured": b_me, "gib_measured": b_me / GIB, "child_cap_gib": _wide_child_cap(child, o),
            **({"restart_copy_sets": copy_sets, "start_time_s": t0} if copy_sets else {}),
            **({"movie_extra_bytes_upper_per_write": ex_up, "movie_extra_bytes_measured_per_write": ex_me} if ex_up else {})}


def fixed_dt_price(child: dict, series: dict, cells: int, o: dict) -> dict:
    """What a fixed_dt child returns, priced on the returned run it restarts from (child.restart_price: one full write 189,927,388 B and constant/ 39,180,617 B, MEASURED on run 20261119-114818's
    0.0103737908; the same mesh and fields, so NO upper-bound ratio: the series' 1.4006 is for a write whose fields are all non-uniform, and this write is the measured one). The WARM-UP returns the copied
    start directory + its stop write + constant/ + the log; a READING child the copied start directory + the last purgeWrite (S25_RT1_PURGE_WRITE) per-step writes + constant/ + the log (purgeWrite covers
    only the writes of this run, so the copied start directory is not purged). Steps: restart_probe_steps (warm-up and reader alike; stop_after_step = restart_source_index + restart_probe_steps). No movie or be set: a fixed step has no
    frame writes of its own (a movie window crossed inside a per-step write directory is one of those writes)."""
    rp = child["restart_price"]
    if cells != o["ref_cells"]:
        raise ValueError(f"{child['child_id']}: restart_price was measured on {o['ref_cells']} cells, this mesh has {cells}: it cannot price the fixed_dt child")
    reader = is_fixed_dt_reader(child)
    steps = int(child["restart_probe_steps"])
    n_full = 1 + (S25_RT1_PURGE_WRITE if reader else 1)
    fixed = steps * (o["log_bytes_per_step"] + o["fo_dat_bytes_per_step"]) + rp["constant_bytes"]
    b = n_full * rp["full_bytes"] + fixed
    return {"cells": cells, "steps": steps, "n_movie_writes": 0, "n_be_writes": 0, "n_full_writes": n_full, "clock_stop_sets": 0, "log_and_dat_bytes": fixed, "bytes": b, "gib": b / GIB,
            "bytes_measured": b, "gib_measured": b / GIB, "child_cap_gib": _wide_child_cap(child, o)}


def y_wide_write_plan(child: dict, series: dict, cells: int) -> dict:
    """child.json `write_plan`: what the child writes if it survives, with the marks it is priced on (the same y_wide_price the output guard and the batch cap use)."""
    plan = y_wide_price(child, series, cells)
    plan["form"] = ("fixed_dt: the copied start write + " + ("the last purgeWrite per-step writes of a reading child" if is_fixed_dt_reader(child) else "one stop write of the warm-up") + " + constant/ + the log, on the measured sizes of the returned run it restarts from" if child.get(RESTART_KIND_KEY) == "fixed_dt"
                    else "continuation of a clock stop or of an end write: the writes after the restart write (price_basis.start_time_s), that write copied into the case, the clock-stop restart sets and the log" if CLOCK_STOP_KEY in child or (child.get(RESTART_KIND_KEY) in (CONTINUATION_KIND, BC_CHANGE_KIND, TEAR_LAYER_RESTART_KIND) and "start_time_s" in (child.get("price_basis") or {}))
                    else "restart probe: restart_probe_steps steps from the source's write; the upper bound of marks inside steps x dtMax, plus the copied restart write" if "restart_source_child" in child
                    else "dry run: the stop's full write plus the marks reached within stop_after_step x dtMax" if "stop_after_step" in child
                    else "per-child schedule: main (full) writes + movie and be windows + restart sets + log, priced on the B85 S1 returned run")
    plan["write_interval_s"] = float(child.get("write_interval_s", series["write_interval_s"]))
    plan["write_schedule"] = json.loads(json.dumps(y_wide_windows(child)))
    return plan


def y_wide_batch_refusal(controls: dict) -> dict:
    """The CE's per-child cap: at most output.child_cap_gib GiB per child, priced on the generated mesh's cell count, with the structural refusals first. Returns {child_id: priced bytes} of every
    wide-series child: the batch cap is NOT checked here but per launch set (y_wide_launch_refusal, S33 case design 2026-11-18 section 4 item 6, ruling D3), once the filter words are read."""
    prices = {}
    for name in Y_WIDE_SERIES:
        series = controls["series"].get(name)
        if series is None:
            continue
        o = series["y_gate"]["wide"]["output"]
        cells = series["y_gate"]["mesh"]["counts"]["nCells"]
        for c in controls["children"]:
            if c["series"] != name:
                continue
            if c.get("mm_role") == "steady":      # a stock-solver child (Y_MM): its own entry refusal and its own price
                y_mm_steady_child_refusal(c, series)
                b = y_mm_steady_price(c, series, cells)["bytes"]
            else:
                y_wide_child_refusal(c, series)       # the structural and interval refusals FIRST: an interval that locks dt must be refused as such, not as a size
                b = y_wide_price(c, series, cells)["bytes"]
            prices[c["child_id"]] = b
            cap = _wide_child_cap(c, o)
            if b > cap * GIB:
                raise ValueError(f"{c['child_id']}: writes {b / GIB:.3f} GiB on its schedule at {cells} cells, over the {cap} GiB per-child cap (design BATCH 86 section 6)")
    for name in AX_SERIES:      # the ax series: its own block through ONE view, its own per-child dispatch (design 2026-11-19-case-ax-retention.md section 10 row 6); y_wide_child_refusal is never called on an ax child
        series = controls["series"].get(name)
        if series is None:
            continue
        view = ax_wide_view(series)
        cells = view["y_gate"]["mesh"]["counts"]["nCells"]
        for c in controls["children"]:
            if c["series"] != name:
                continue
            b = ax_price(c, series, view, cells)
            prices[c["child_id"]] = b
            cap = view["y_gate"]["wide"]["output"]["child_cap_gib"]
            if b > cap * GIB:
                raise ValueError(f"{c['child_id']}: writes {b / GIB:.3f} GiB on its schedule at {cells} cells, over the {cap} GiB per-child cap (design 2026-11-19-case-ax-retention.md section 10 row 6)")
    return prices


def y_wide_launch_refusal(controls: dict, prices: dict, selected: list, only: list) -> None:
    """The CE's batch cap, per LAUNCH SET (S33 case design 2026-11-18 section 4 item 6, ruling D3): output.batch_cap_gib GiB for the children of a wide series that this run generates (`selected`, the
    command-line filter words = one entry of the notebook's LAUNCHES). With NO filter every child is selected, so the whole series is priced and an unfiltered launch is refused exactly as before; the
    cap no longer bounds the series' total on Drive. `prices` is y_wide_batch_refusal's."""
    for name in Y_WIDE_SERIES:
        series = controls["series"].get(name)
        if series is None:
            continue
        o = series["y_gate"]["wide"]["output"]
        cells = series["y_gate"]["mesh"]["counts"]["nCells"]
        ids = [c["child_id"] for c in selected if c["series"] == name]
        total = sum(prices[i] for i in ids)
        if total > o["batch_cap_gib"] * GIB:
            scope = f"the launch set {only} writes" if only else "its children write"
            raise ValueError(f"series {name}: {scope} {total / GIB:.3f} GiB together at {cells} cells ({len(ids)} children), over the {o['batch_cap_gib']} GiB batch cap "
                             f"(per launch set: name the launch's children on the command line; with no filter the whole series is priced)")
    for name in AX_SERIES:      # the same cap, per launch set, on the ax series' own view (the message keeps the form generate_whole_matrix.CAP splits on)
        series = controls["series"].get(name)
        if series is None:
            continue
        o = ax_wide_view(series)["y_gate"]["wide"]["output"]
        cells = ax_wide_view(series)["y_gate"]["mesh"]["counts"]["nCells"]
        ids = [c["child_id"] for c in selected if c["series"] == name]
        total = sum(prices[i] for i in ids)
        if total > o["batch_cap_gib"] * GIB:
            scope = f"the launch set {only} writes" if only else "its children write"
            raise ValueError(f"series {name}: {scope} {total / GIB:.3f} GiB together at {cells} cells ({len(ids)} children), over the {o['batch_cap_gib']} GiB batch cap "
                             f"(per launch set: name the launch's children on the command line; with no filter the whole series is priced)")


def y_wide_child_refusal(child: dict, series: dict) -> None:
    """The wide series' child keys. Three forms: a CLOT child (the stadium, the series' clot_override), a GATE child (clot_override {"shape": "none"}: flow only, c = +1 everywhere) and a DRY-RUN child
    (stop_after_step, an integer, with its own backstop end time and a short wall budget; its dictionary is the child's it dry-runs). Every child names its drive (inlet_pressure_m2_s2), its own
    end time and write schedule, and its wall budget; every Y-child key the wide series never reads is refused."""
    cid = child["child_id"]
    reader = is_fixed_dt_reader(child)      # a fixed_dt reading child: a sibling restart with a full write every step (fixed_dt_refusal has already held its keys)
    for key in ("wall_shear_rate_1_s", "mean_velocity_m_s", "frame_interval_s", "frame_fields", "s26_smoke_arm", S26_CHECK_KEY, S26_INJECT_KEY,
                "write_every_step", "restart_from_child", "restart_index", "solver_library"):
        if key in child and not (reader and key in FIXED_DT_READER_OWN_KEYS) and not (key == "solver_library" and child[key] in ADAPTIVE_DT_LIBRARIES + GATE_LIBRARIES and "stop_after_step" in child and not reader) and not (key == "solver_library" and child[key] in GATE_LIBRARIES and child.get(RESTART_KIND_KEY) == CONTINUATION_KIND) and not (key == "solver_library" and child[key] in ("s45", "s46") and child.get(RESTART_KIND_KEY) == S47_ARM_KIND) and not (key == "solver_library" and child[key] == "s47" and child.get(RESTART_KIND_KEY) == S48_ARM_KIND):
            raise ValueError(f"{cid}: {key} is not a wide-series key (the drive is the child's inlet_pressure_m2_s2, the schedule is its write_schedule; the live S26.1 build runs it); "
                             f"here it would be silently inert or would override the pre-registration")
    p_in = child.get("inlet_pressure_m2_s2")
    if child["series"] in Y_MM_SERIES:
        y_mm_child_refusal(child, series)       # the inlet is the series' fanPressure: no per-child p_in; the material and the seed are the series'
    elif not _is_number(p_in) or not p_in > 0:
        raise ValueError(f"{cid}: a wide-series child names its drive: inlet_pressure_m2_s2 {p_in!r} must be a positive number (kinematic, m2/s2; the pair differs ONLY here)")
    wide_schedule_refusal(child, series, stadium=True)


def wide_schedule_refusal(child: dict, series: dict, stadium: bool) -> None:
    """The schedule half of y_wide_child_refusal, MOVED unchanged (wall budget, price_basis, end time, dt keys, the clot_override key test, write_schedule, the interval rule, the end-time rule);
    `stadium` False skips the clot_override test (the stadium's keys are the Y series': the ax series' schedule half is ax_schedule_refusal)."""
    cid = child["child_id"]
    reader = is_fixed_dt_reader(child)
    dry = "stop_after_step" in child
    wh = child.get("wall_budget_h")
    if dry:
        import step_stop_watcher as _ssw      # THE bound of a step stop (BATCH 111): the watcher refuses less, so the generator may not admit less (docket 20261207-0910 report 03: S48_AR at 1 never armed its stop)
        if not _plain_int(child["stop_after_step"]) or child["stop_after_step"] < _ssw.MIN_STOP_AFTER_STEP:
            raise ValueError(f"{cid}: stop_after_step {child['stop_after_step']!r} must be an integer >= {_ssw.MIN_STOP_AFTER_STEP} (the dry-run child stops after that many steps; scripts/step_stop_watcher.py MIN_STOP_AFTER_STEP: it refuses less and the stop is never armed)")
        wall_max = restart_probe_wall_max_h(child) if ("restart_source_child" in child or reader) else S25_RT1_WALL_BUDGET_MAX_H     # a restart probe's own cap (restart_probe_refusal holds the same number; its kind's when it names one)
        if isinstance(wh, bool) or not isinstance(wh, (int, float)) or not 0 < wh <= wall_max:
            raise ValueError(f"{cid}: a dry-run wide child needs wall_budget_h in (0, {wall_max}] h (the backstop; got {wh!r})")
        if "price_basis" in child:
            raise ValueError(f"{cid}: price_basis is not a dry-run key (its steps are stop_after_step); here it would be silently inert")
    else:
        if isinstance(wh, bool) or not isinstance(wh, (int, float)) or not 0 < wh <= Y_WALL_BUDGET_MAX_H:
            raise ValueError(f"{cid}: a wide-series child needs wall_budget_h in (0, {Y_WALL_BUDGET_MAX_H:g}] h (the stopAtClockTime backstop inside one session, Y_WALL_BUDGET_MAX_H); got {wh!r}")
        pb = child.get("price_basis")
        want_pb = sorted(WIDE_PRICE_KEYS + (("start_time_s",) if CLOCK_STOP_KEY in child or (child.get(RESTART_KIND_KEY) in (CONTINUATION_KIND, BC_CHANGE_KIND, TEAR_LAYER_RESTART_KIND) and isinstance(pb, dict) and "start_time_s" in pb) else ()))      # start_time_s: a clock-stop continuation is priced from the stop write (y_wide_price)
        if not isinstance(pb, dict) or sorted(k for k in pb if not k.startswith("_")) != want_pb:
            raise ValueError(f"{cid}: price_basis must hold exactly {want_pb} (the steps and the clock-stop restart sets the output is priced on{', and the write the continuation is priced from' if "start_time_s" in want_pb else ''}); got {pb!r}")
        if not _plain_int(pb["steps_upper"]) or pb["steps_upper"] < 1 or not _plain_int(pb["clock_stop_sets"]) or pb["clock_stop_sets"] < 0:
            raise ValueError(f"{cid}: price_basis.steps_upper must be an integer >= 1 and clock_stop_sets an integer >= 0 (got {pb!r})")
    et = child.get("end_time_s")
    probe = "restart_source_child" in child or reader       # S28 R5: a restart probe (and a fixed_dt reading child) carries its source's end time (its dictionary differs from the source's in run control only); restart_probe_refusal holds the rest
    past_ok = child.get(RESTART_KIND_KEY) == "fixed_dt" and not reader      # S41 Stage 0: a warm-up's end lies past its source's by (steps + 1..2) dt (fixed_dt_end_refusal)
    if not _is_number(et) or not 0.0 < float(et) <= (math.inf if past_ok else float(series["end_time_s"]) + 1e-12) or (dry and not probe and not float(et) < float(series["end_time_s"])):
        raise ValueError(f"{cid}: end_time_s {et!r} must be named by the child, inside (0, {series['end_time_s']}] s ({'a backstop shorter than the horizon' if dry and not probe else 'its own end'})")
    for key in ("delta_t_s", "max_delta_t_s"):
        if key in child and (isinstance(child[key], bool) or not isinstance(child[key], (int, float)) or not 0 < child[key] <= series[key]):
            raise ValueError(f"{cid}: {key} {child[key]!r} must be a positive number not above the series' {series[key]!r}")
    if stadium:
        sc = child.get("clot_override", {})
        import y_plug
        inert = [k for k in sc if k not in y_plug.STADIUM_KEYS and not k.startswith("_")]
        if inert:
            raise ValueError(f"{cid}: clot_override holds {inert}, which the stadium never reads (silently inert); it reads exactly {list(y_plug.STADIUM_KEYS)}")
    # THE WRITE SCHEDULE and the interval rule on the child's own inputs (the WRITTEN controlDict is checked again, y_wide_controldict_apply).
    dtm = float(child.get("max_delta_t_s", series["max_delta_t_s"]))
    wi = child.get("write_interval_s", series["write_interval_s"])
    sched = child.get("write_schedule")
    if not isinstance(sched, dict):
        raise ValueError(f"{cid}: a wide-series child names its write_schedule: {{set: [[from_s, to_s, interval_s], ...]}} for the sets {list(WIDE_SET_NAMES)} (the main writer is write_interval_s)")
    names = sorted(k for k in sched if not k.startswith("_"))
    if "movie" not in names or [n for n in names if n not in WIDE_SET_NAMES]:
        raise ValueError(f"{cid}: write_schedule holds {names}; it must hold 'movie' and may hold 'be' (the series' write sets {list(WIDE_SET_NAMES)}); anything else would be silently inert")
    objs = [("main writer write_interval_s", wi, ())]
    last_movie_end = None
    for sname, wins in y_wide_windows(child).items():
        if not isinstance(wins, list) or not wins or any(len(w) != 3 or not all(_is_number(v) for v in w) for w in wins):
            raise ValueError(f"{cid}: write_schedule.{sname} must be a non-empty list of [from_s, to_s, interval_s] numbers")
        prev_to = 0.0
        for k, (a, b, iv) in enumerate(wins):
            if not (a >= prev_to - 1e-12 and b > a and iv > 0 and b <= float(series["end_time_s"]) + 1e-12 and (dry or b <= float(et) + 1e-12)):
                raise ValueError(f"{cid}: write_schedule.{sname} window {k} {[a, b, iv]} must start at or after the previous window's end ({prev_to}), run forward, and end by the "
                                 f"{'series horizon' if dry else 'child end time'}")
            if k == 0 and a != 0.0:
                raise ValueError(f"{cid}: write_schedule.{sname} must start at 0 (window 0 starts at {a!r})")
            prev_to = b
            objs.append((f"{sname}Set{k}", iv, (a, b)))
        if sname == "movie":
            last_movie_end, last_movie_iv = wins[-1][1], wins[-1][2]
    adjustable_interval_refusal(cid, dtm, objs)
    if not dry:
        r = float(et) - last_movie_end
        if not (0.5 * dtm < r <= 0.1 * last_movie_iv + 1e-12):
            raise ValueError(f"{cid}: end_time_s {et!r} is {r:.3e} s past the last movie mark {last_movie_end!r}; it must be in (max_delta_t_s/2, 0.1 x the movie interval] = "
                             f"({0.5 * dtm:.3e}, {0.1 * last_movie_iv:.3e}] s: the stop threshold is endTime - dt/2 (Time::run), so the last mark is written only if the end lies strictly past it")


def y_dict_inlet_x_m(text: str) -> float:
    """The x (m) of the inlet: the smallest x of the labelled z = 0 vertices (the straight parent starts there; y_dict_facts' own vertex pattern)."""
    ctm = float(re.search(r"convertToMeters\s+([-+0-9.eE]+)", text).group(1))
    xs = [float(x) for x, _y, z in re.findall(r"\(\s*([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s*\)\s*//\s*\d+\s+\w+", text) if float(z) == min(float(zz) for _a, _b, zz in re.findall(r"\(\s*([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s*\)\s*//\s*\d+\s+\w+", text))]
    return min(xs) * ctm


def y_wide_floors(child_id: str, g: dict, clot: dict, ext: dict | None, series: dict, child: dict) -> dict:
    """The 'stadium' clot shape of the wide series: its keys, its anchors against the pinned dictionary and the floors, MEASURED on the GENERATED q field:
      * the ROW RULE (y_plug.measure_fluid_rows / rows_refusal; design BATCH 86 section 1): on EACH side at least `fluid_rows_floor` rows with q > 0.5 between the q = 0.5 contour and the wall,
        counted with the local wall-normal cell size. REFUSED otherwise. It replaces the 3 epsilonC lumen-gap floor for this series (3 epsilonC = 9 um is more than the whole gap on this
        mesh); the waived margin is recorded (`gap_3eps_waived`). q is drawn at the replica's cell centres (cells_ref) from the exact function y_initialise.py draws on the real 0/C, and the
        walls are the replica's (wall_ref); y_initialise.py measures AGAIN on the real polyMesh.
      * the arithmetic pre-check: the closer contour gap leaves room for the floor's rows; the rear is 1 D0 clear of the inlet.
      * the attachment guard (a wall-cell c <= -0.9 is a clot cell at the wall): the wall-row cell is fluid by the row rule (its q is recorded).
    -> the block written to constant/yGate.json (`plug`) and child.json."""
    import y_plug
    if ext is None or y_series_kind(ext) != "wide":
        raise ValueError(f"{child_id}: the 'stadium' clot shape is drawn by scripts/y_gate/y_initialise.py on the wide series' Y mesh and is refused on every series but "
                         f"{', '.join(Y_WIDE_SERIES)} (the channel initialiser knows no such shape; here it would be silently inert)")
    D0, eps = ext["geometry_sim"]["D0_m"], g["interface_width_m"]
    floor = ext["wide"]["fluid_rows_floor"]
    p = {k: clot[k] for k in y_plug.STADIUM_KEYS if k in clot}
    anchors = y_plug.dict_anchors((CASE / ext["mesh"]["blockMeshDict"]).read_text())
    geom = y_plug.stadium_geometry(p, D0, eps, anchors)
    inlet_x = -4.0                      # s262: the inlet is 4 D0 upstream of the node (design 2026-10-18 section 1); Y_MM: the lengthened dictionary's own inlet
    if "y_mm" in series:
        inlet_x = y_dict_inlet_x_m((CASE / ext["mesh"]["blockMeshDict"]).read_text()) / D0
    if geom["rear_x_D0"] < inlet_x + 1.0:
        raise ValueError(f"{child_id}: the stadium's rear x = {geom['rear_x_D0']:.4f} D0 lies within 1 D0 of the inlet (x = {inlet_x:g} D0)")
    rows, _quads, _pts, wall = y_wide_replica(ext)
    if len(rows) != ext["mesh"]["counts"]["nCells"] or len(wall) != ext["mesh"]["patches"]["wall"]:
        raise ValueError(f"{child_id}: cells_ref has {len(rows)} rows (want {ext['mesh']['counts']['nCells']}), wall_ref {len(wall)} (want {ext['mesh']['patches']['wall']})")
    centres = [(r[0], r[1]) for r in rows]
    c = y_plug.c_field_stadium(centres, p, D0, eps, anchors)
    if not (min(c) < -0.99 and max(c) > 0.99):
        raise ValueError(f"{child_id}: the stadium's c ranges over [{min(c):.4f}, {max(c):.4f}] on the replica: no bulk clot or no open lumen")
    gap = y_plug.measure_fluid_rows(centres, c, wall, eps)
    y_plug.rows_refusal(gap, child_id, floor)             # REFUSES fewer than `floor` fluid rows on either side, on the generated q (the authority)
    # The arithmetic form of the same rule, AFTER the measurement so that it cannot mask it: on this straight parent the closer contour gap must exceed (floor - 1/2) wall-normal cells. A
    # disagreement with the measurement (the measurement passed, the arithmetic does not) means the closest approach is not where the arithmetic looks: refused, and named.
    dn_par = D0 / ext["geometry_sim"]["N"][0]
    if geom["parent_wall_gap_D0"] * D0 <= (floor - 0.5) * dn_par:
        raise ValueError(f"{child_id}: the measured rows pass but the closer contour gap {geom['parent_wall_gap_D0']:.4f} D0 = {geom['parent_wall_gap_D0'] * D0 / dn_par:.3f} wall-normal cells does "
                         f"not exceed {floor - 0.5:g} (the arithmetic form of the row rule disagrees with the measurement)")
    facts = y_plug.saddle_cell_facts(rows, c, float(child["skeleton_volume_fraction"]))
    out = {k: clot[k] for k in y_plug.STADIUM_KEYS if k in clot}
    out.update({
        "D0_m": D0, "interface_width_m": eps, "resolved_D0": geom, "gap_rule": "rows", "fluid_rows_floor": floor,
        "wall_gap_replica": {k: v for k, v in gap.items()},
        "fluid_rows": {"upper": gap["n_fluid_upper"], "lower": gap["n_fluid_lower"], "floor": floor},
        "wall_row_q": {"upper": gap["wall_row_q_upper"], "lower": gap["wall_row_q_lower"]},
        "gap_3eps_waived": {"gap_all_interface_widths": gap["gap_all_interface_widths"], "floor_interface_widths": y_plug.GAP_FLOOR_EPS,
                            "why": "3 epsilonC = 9 um exceeds the whole gap on this mesh (design BATCH 86 section 1: no gap cell is pure fluid; the wall-row q is about 0.72)"},
        "h_c": facts,
    })
    return out


def y_wide_function_objects(ext: dict, child: dict, series: dict) -> str:
    """The wide series' function objects after the flux objects: (1) surfaceFieldValue orientedSum(phi) on the plane faceZone of each daughter (OF-13 surfaceFieldValue.H usage: the `faceZone`
    entry is a zoneGenerator dictionary, plane_zoneGenerator.H: type plane, point, normal, include; read in /Volumes/OpenFOAM-13/source), every step (timeStep, which never pulls dt:
    timeControl.C timeToNextAction returns vGreat for it); (2) the write sets as writeObjects windows (adjustableRunTime, OF-13 timeControl: startTime / endTime / the interval;
    timeToNextAction() puts dt on the grid, Time.C L70-96), writeOption autoWrite: only objects the solver itself writes, and at a main write time the main write does it
    (writeObjects.C L69-98). Each window's endTime carries WIDE_WINDOW_SLACK_S so that a mark reached to rounding error is still inside."""
    wb = ext["wide"]
    s = y_wide_plane_flux_objects(ext)
    for sname, wins in y_wide_windows(child).items():
        for k, (a, b, iv) in enumerate(wins):
            s += (f"    {sname}Set{k}\n    {{\n        type            writeObjects;\n        libs            (\"libutilityFunctionObjects.so\");\n"
                  f"        objects         ({' '.join(y_wide_write_set(ext, child, sname))});\n        writeOption     autoWrite;\n        writeControl    adjustableRunTime;\n"
                  f"        writeInterval   {float(iv):.16g};\n        startTime       {float(a):.16g};\n        endTime         {_win_end(b):.16g};\n    }}\n")
    return s


def y_wide_controldict_readback(control_text: str, child_id: str, ext: dict, child: dict) -> None:
    """The WRITTEN controlDict's function objects against the schedule: the plane flux objects (type, control, selection, point, normal, include, operation, fields) and every write window
    (name, objects, interval, startTime, endTime), and NO other function object than the wall budget, the step stop, the four flux objects and these."""
    wb = ext["wide"]
    blocks = controldict_function_blocks(control_text)
    want_names = {"wallBudget", "inletFlux", "outletFlux", "inletP", "outletP"} | set(WIDE_ZONE_FLUX_OBJECTS)
    if child["series"] in Y_MM_SERIES:      # the magSqr helper and the inlet average gate G4 reads
        import y_mm
        want_names |= set(y_mm.FO_NAMES)
        y_mm.function_objects_check(blocks)
    if "stop_after_step" in child:
        want_names.add("stopAfterStep")
    if FMDT_KEY in child:
        want_names.add(FMDT_OBJECT)
        fmdt_readback(blocks, child, None)
    for pl in y_wide_planes(ext):
        b = blocks.get(pl["flux_object"])
        if b is None:
            raise ValueError(f"{child_id}: wide controlDict lacks the plane flux object {pl['flux_object']}")
        zone = re.search(r"faceZone\s*\{(.*?)\}", b, flags=re.S)
        vec = lambda key, src: [float(v) for v in re.search(rf"\b{key}\s*\(\s*({FLOAT_RE})\s+({FLOAT_RE})\s+({FLOAT_RE})\s*\)\s*;", src).groups()] if re.search(rf"\b{key}\s*\(", src) else None
        got = {k: re.search(rf"\b{k}\s+([^;\s]+)\s*;", b) for k in ("type", "writeControl", "writeInterval", "writeFields", "operation")}
        zt = {k: re.search(rf"\b{k}\s+([^;\s]+)\s*;", zone.group(1)) for k in ("type", "name", "include")} if zone else {}
        pt, nm = (vec("point", zone.group(1)), vec("normal", zone.group(1))) if zone else (None, None)
        if (zone is None or got["type"] is None or got["type"].group(1) != "surfaceFieldValue" or got["writeControl"] is None or got["writeControl"].group(1) != "timeStep"
                or got["writeInterval"] is None or float(got["writeInterval"].group(1)) != 1.0 or got["writeFields"] is None or got["writeFields"].group(1) != "no"
                or got["operation"] is None or got["operation"].group(1) != "orientedSum" or not re.search(r"\bfields\s*\(\s*phi\s*\)\s*;", b)
                or re.search(r"\b(patch|patches|sampledSurface)\b", b) or zt.get("type") is None or zt["type"].group(1) != "plane" or zt["name"] is None or zt["name"].group(1) != pl["name"]
                or zt["include"] is None or zt["include"].group(1) != pl["include"] or pt is None or nm is None
                or any(abs(a - c) > 1e-9 * max(abs(c), 1e-300) + 1e-18 for a, c in zip(pt, pl["point"])) or any(abs(a - c) > 1e-12 for a, c in zip(nm, pl["normal"]))):
            raise ValueError(f"{child_id}: wide controlDict {pl['flux_object']} reads back as {b.strip()!r}, not the orientedSum(phi) of the plane {pl['name']} at {pl['point']} normal {pl['normal']} include {pl['include']}")
    for sname, wins in y_wide_windows(child).items():
        for k, (a, bnd, iv) in enumerate(wins):
            name = f"{sname}Set{k}"
            want_names.add(name)
            b = blocks.get(name)
            if b is None:
                raise ValueError(f"{child_id}: wide controlDict lacks the write object {name}")
            got_objects = re.search(r"\bobjects\s*\(([^)]*)\)\s*;", b)
            got = {kk: re.search(rf"\b{kk}\s+([^;\s]+)\s*;", b) for kk in ("type", "writeOption", "writeControl", "writeInterval", "startTime", "endTime")}
            if (not got_objects or got_objects.group(1).split() != y_wide_write_set(ext, child, sname) or got["type"] is None or got["type"].group(1) != "writeObjects"
                    or got["writeOption"] is None or got["writeOption"].group(1) != "autoWrite" or got["writeControl"] is None or got["writeControl"].group(1) != "adjustableRunTime"
                    or got["writeInterval"] is None or float(got["writeInterval"].group(1)) != float(iv) or got["startTime"] is None or float(got["startTime"].group(1)) != float(a)
                    or got["endTime"] is None or float(got["endTime"].group(1)) != float(_win_end(bnd))):
                raise ValueError(f"{child_id}: wide controlDict {name} reads back as {b.strip()!r}, not the write set {sname} {y_wide_write_set(ext, child, sname)} / interval {iv} / start {a} / end {_win_end(bnd)}")
    extra = sorted(set(blocks) - want_names)
    if extra:
        raise ValueError(f"{child_id}: wide controlDict carries the function objects {extra}, which the schedule does not declare (the BATCH 85 lock objects gateFine*/gateCoarse/fullFineLate are removed)")


FLOAT_RE = r"[-+0-9.eE]+"


def y_wide_controldict_apply(control: Path, child_id: str, child: dict, series: dict, ext: dict, wi: float, et: float) -> None:
    """The wide series' write schedule, written and READ BACK from the file. The main writer keeps writeControl adjustableRunTime (the adaptive-dt block set it) at writeInterval = the child's
    write_interval_s (the FULL set, every field the solver writes), endTime, purgeWrite 0; the movie and be windows (y_wide_function_objects), the flux objects, the plane flux objects,
    the wallBudget, and stopAfterStep exactly when the child names stop_after_step. THE INTERVAL RULE is applied to the written text: every adjustableRunTime interval >= 20 dtMax, an integer
    multiple of dtMax, every window edge on its own grid. maxDeltaT is read back against the child's. No setTimeStep anywhere (design 4, F4: it sets dt directly and bypasses the minimum and
    the margin; the solver refuses it too), nor any other dt-setting object."""
    every = is_fixed_dt_reader(child)       # a fixed_dt reading child writes a full directory every step (rt1_controldict_apply wrote it; the movie windows stay)
    want_wc, want_wi, want_pw = ("timeStep", 1.0, str(S25_RT1_PURGE_WRITE)) if every else ("adjustableRunTime", wi, "0")
    replace_entry(control, "writeControl", want_wc)
    replace_entry(control, "writeInterval", 1 if every else wi)
    replace_entry(control, "endTime", et)
    replace_entry(control, "purgeWrite", want_pw)
    text = re.sub(r"//[^\n]*", "", control.read_text())
    top = text.split("functions", 1)[0]
    got = (re.findall(r"(?m)^\s*writeControl\s+([^;\s]+)\s*;", top), re.findall(r"(?m)^\s*writeInterval\s+([^;\s]+)\s*;", top),
           re.findall(r"(?m)^\s*endTime\s+([^;\s]+)\s*;", top), re.findall(r"(?m)^\s*purgeWrite\s+([^;\s]+)\s*;", top),
           re.findall(r"(?m)^maxDeltaT\s+([^;\s]+)\s*;", text))       # maxDeltaT is appended after the functions block (add_or_replace_entry)
    dtm = float(child.get("max_delta_t_s", series["max_delta_t_s"]))
    if (got[0], got[3]) != ([want_wc], [want_pw]) or [float(v) for v in got[1]] != [want_wi] or [float(v) for v in got[2]] != [et] or [float(v) for v in got[4]] != [dtm]:
        raise ValueError(f"{child_id}: wide controlDict writes {got!r}, not {want_wc} / {want_wi!r} / endTime {et!r} / purgeWrite {want_pw} / maxDeltaT {dtm!r}")
    if re.search(r"setTimeStep", text):
        raise ValueError(f"{child_id}: the wide controlDict declares a setTimeStep function object: it sets dt directly and bypasses the S26.1 minimum and margin (design 4, F4)")
    if "stopWatcher" in text or "probesPU" in text or "frames" in text:
        raise ValueError(f"{child_id}: wide controlDict carries a watcher, probe or frame object of the clot series")
    mm_objects = ()
    if child["series"] in Y_MM_SERIES:
        import y_mm
        mm_objects = tuple(y_mm.FO_NAMES)
    for name in ("inletFlux", "outletFlux", "inletP", "outletP") + WIDE_ZONE_FLUX_OBJECTS + mm_objects:
        if len(re.findall(rf"(?m)^\s*{name}\s*\{{", text)) != 1:
            raise ValueError(f"{child_id}: wide controlDict must hold exactly one {name} function object")
    if len(re.findall(r"(?m)^\s*stopAfterStep\s*\{", text)) != (1 if "stop_after_step" in child else 0):
        raise ValueError(f"{child_id}: wide controlDict must hold {'exactly one' if 'stop_after_step' in child else 'no'} stopAfterStep function object")
    y_wide_controldict_readback(text, child_id, ext, child)
    controldict_interval_refusal(text, child_id, dtm)


def y_gate_install_mesh(case: Path, ext: dict) -> None:
    """The mesh: the pinned dictionary BYTE FOR BYTE, then the y_gate block as constant/yGate.json (read by the setup scripts). `ext` is the series' y_gate block, plus the
    resolved `plug` block for a plug child (y_initialise.py draws it)."""
    src = CASE / ext["mesh"]["blockMeshDict"]
    dst = case / "system" / "blockMeshDict"
    shutil.copyfile(src, dst)
    if dst.read_bytes() != src.read_bytes() or _sha256_file(dst) != ext["mesh"]["blockMeshDict_sha256"]:
        raise ValueError(f"{dst} is not byte-identical to {src}")
    (case / "constant" / "yGate.json").write_text(json.dumps(ext, indent=1) + "\n")


def y_gate_configure_fields(case: Path, u_mean: float, spec: dict) -> None:
    """The 0/ boundaryField of every field on every patch (design section 3), through the mural gate's field_boundary(). Same signature as
    mural_gen.configure_fields. The patch names are the Y mesh's (inlet, outlet, wall, front, back), never the template's or the channel's."""
    if not spec.get("pressure_driven"):
        raise ValueError("the Y path is pressure-driven (a fixed inlet velocity would force the flow through anything, design section 3); got "
                         f"pressure_driven={spec.get('pressure_driven')!r}")
    dp = spec["inlet_pressure_m2_s2"]
    fb = mural_gen.field_boundary
    empties = "    front { type empty; }\n    back { type empty; }"
    # BATCH 86 (the wide series): U is zeroGradient at the outlets as at the inlet (Y_WIDE_BCS); every other Y series keeps pressureInletOutletVelocity at the outlets (the type B80/B81 ran with).
    outlet_u = "zeroGradient" if spec.get("outlet_u_zero_gradient") else "pressureInletOutletVelocity"
    outlet_u_entry = "{ type zeroGradient; }" if outlet_u == "zeroGradient" else "{ type pressureInletOutletVelocity; value uniform (0 0 0); }"
    fb(case / "0" / "U", "    inlet { type zeroGradient; }\n"
       f"    outlet {outlet_u_entry}\n    wall {{ type noSlip; }}\n" + empties)
    if spec.get("mm_fan"):                      # Y_MM: the resistive inlet, p = P - R Q - |U|^2/2 (y_mm.fan_entry: every keyword fanPressure / totalPressure / dynamicPressure reads)
        import y_mm
        p_inlet = y_mm.fan_entry(*spec["mm_fan"]) + "\n"
    else:
        p_inlet = f"    inlet {{ type fixedValue; value uniform {dp:.12g}; }}\n"
    arm = spec.get("resistance_arm")
    if arm is not None and not spec.get("mm_fan"):
        raise ValueError("a resistance_arm is read only on a fanPressure (Y_MM) child: its inlet R is the fanCurve's")
    import restart_driver      # BATCH 113: the ONE text of the resistance outlet, the one bc_change_compare requires
    p_outlet = (restart_driver.resistance_outlet_entry(arm["Rd1"], arm["Rd2"]) + "\n") if arm is not None else "    outlet { type fixedValue; value uniform 0; }\n"
    fb(case / "0" / "p", p_inlet + p_outlet + "    wall { type zeroGradient; }\n" + empties)
    wall_entry = mural_gen.us_bottom_entry({"wall_condition": spec["wall_condition"], "adhesive_strength_pa": spec["adhesive_strength_pa"],
                                            "eulerian_solid": spec["eulerian_solid"], "wall_bond_free": spec["wall_bond_free"]})
    if not wall_entry.startswith("    bottom\n"):
        raise ValueError("mural_gen.us_bottom_entry no longer starts with `    bottom`; the wall entry cannot be renamed")
    fb(case / "0" / "Us", "    inlet { type zeroGradient; }\n    outlet { type zeroGradient; }\n"
       + wall_entry.replace("    bottom\n", "    wall\n", 1) + "\n" + empties)
    fb(case / "0" / "w", "    inlet { type fixedValue; value uniform 1; }\n    outlet { type zeroGradient; }\n"
       "    wall { type zeroGradient; }\n" + empties)
    for name in ("c", "Dg", "H", "muC"):
        fb(case / "0" / name, "    inlet { type zeroGradient; }\n    outlet { type zeroGradient; }\n    wall { type zeroGradient; }\n" + empties)


def y_gate_readback_fields(case: Path, child_id: str, wide: bool = False, bcs: dict | None = None, fan: tuple | None = None, inlet_u: float | None = None, arm: dict | None = None) -> None:
    """Every generated 0/ field read back from the WRITTEN file against Y_GATE_BCS (Y_WIDE_BCS for the wide series: U zeroGradient at the outlets too): exactly the five patches, each with the
    declared type; the Us wall carries adhesiveStrength > 0, sigma sigmaElastic, q, and injury and bonded uniform 0 (no clot, no bond at the wall). The inlet p is read back as a number:
    positive, and equal to the case's own p_in (constant/yGate.json carries none; child.json is written later, so the generator compares it with the child's value in main)."""
    import y_gate_report as yr
    # `fan` = (P, R) of a Y_MM child: the table is Y_MM_BCS (p inlet fanPressure) and the written entry is read back against P and R; `bcs` overrides the table (MM_STEADY: U and p only);
    # `inlet_u` = v_bar of MM_STEADY (Amendment 3): the U inlet is fixedValue uniform (inlet_u 0 0), read back from the written file, and a zeroGradient p inlet has no value to read (the "positive" read applies to a fixed or fan inlet only)
    table = bcs if bcs is not None else Y_MM_BCS if fan is not None else Y_WIDE_BCS if wide else Y_GATE_BCS
    if arm is not None:      # BATCH 113 bc_change: the p outlet is the arm's codedFixedValue, nothing else changes
        table = {f: dict(b, **({"outlet": "codedFixedValue"} if f == "p" else {})) for f, b in table.items()}
    for field, want in table.items():
        f = case / "0" / field
        if not f.is_file():
            if field in ("thetaC", "thetaH"):
                continue                           # written by seed_stage2_content.py at setup, read back there and by the dry run
            raise ValueError(f"{child_id}: 0/{field} is absent")
        text = re.sub(r"//[^\n]*", "", f.read_text())
        body = yr._brace_block(text, text.find("boundaryField"))
        got = {}
        for m in re.finditer(r"(?m)^\s*(\w+)\s*\{", body):
            blk = yr._brace_block(body, m.start())
            t = re.search(r"\btype\s+(\w+)\s*;", blk)
            got[m.group(1)] = (t.group(1) if t else None, blk)
        if set(got) != set(want):
            raise ValueError(f"{child_id}: 0/{field} names the patches {sorted(got)}, the mesh has {sorted(want)}")
        for patch, ty in want.items():
            if got[patch][0] != ty:
                raise ValueError(f"{child_id}: 0/{field} patch {patch} is {got[patch][0]!r}, the table says {ty!r}")
        if field == "Us":
            blk = got["wall"][1]
            for k in ("adhesiveStrength", "sigma", "q", "injury", "bonded", "value"):
                if not re.search(rf"\b{k}\b", blk):
                    raise ValueError(f"{child_id}: 0/Us wall lacks {k}")
            if not (re.search(r"injury\s+uniform\s+0\s*;", blk) and re.search(r"bonded\s+uniform\s+0\s*;", blk)):
                raise ValueError(f"{child_id}: 0/Us wall: injury and bonded must be `uniform 0` (no clot, no bond)")
            if not re.search(r"sigma\s+sigmaElastic\s*;", blk) or not float(re.search(r"adhesiveStrength\s+([-+0-9.eE]+)", blk).group(1)) > 0:
                raise ValueError(f"{child_id}: 0/Us wall: sigma must be sigmaElastic and adhesiveStrength > 0")
        if field == "U" and inlet_u is not None:
            mu = re.search(r"inlet\s*\{[^}]*value\s+uniform\s+\(\s*(\S+)\s+(\S+)\s+(\S+)\s*\)", body)
            if mu is None:
                raise ValueError(f"{child_id}: 0/U inlet carries no `value uniform (u 0 0)` (Amendment 3: the steady inlet is a velocity)")
            got_u = tuple(float(g) for g in mu.groups())
            if not (math.isclose(got_u[0], inlet_u, rel_tol=1e-12) and got_u[1] == 0.0 and got_u[2] == 0.0):
                raise ValueError(f"{child_id}: 0/U inlet value is {got_u!r}, it must be ({inlet_u!r} 0 0): v_bar_sim along the parent axis (Amendment 3)")
        if field == "p":
            if want["inlet"] != "zeroGradient":
                v = float(re.search(r"inlet\s*\{[^}]*value\s+uniform\s+([-+0-9.eE]+)", body).group(1))
                if v <= 0:
                    raise ValueError(f"{child_id}: 0/p inlet {v!r} must be positive")
            v0 = float(re.search(r"outlet\s*\{[^}]*value\s+uniform\s+([-+0-9.eE]+)", body).group(1))
            if v0 != 0.0:
                raise ValueError(f"{child_id}: 0/p outlet {v0!r} must be 0 (the drive is the inlet pressure alone)")
            # BATCH 113 (arm design Rev 3 sec. 3, the L4599 blindness): the regex above reads a codedFixedValue's `value uniform 0` too. A coded outlet is admitted only for a resistance arm, only as THE entry, with
            # Rd1 and Rd2 parsed from its code equal to the arm's (rel 0); any other codedFixedValue anywhere is refused.
            import restart_driver
            coded = re.findall(r"\bcodedFixedValue\b", text)
            if arm is None and coded:
                raise ValueError(f"{child_id}: 0/p holds a codedFixedValue entry and the child names no resistance_arm")
            if arm is not None:
                rd = [m.groups() for m in restart_driver.RESISTANCE_OUTLET_RD.finditer(got["outlet"][1])]
                if len(coded) != 1 or rd != [(repr(float(arm["Rd1"])), repr(float(arm["Rd2"])))] or " ".join(got["outlet"][1].split()) != " ".join(restart_driver.resistance_outlet_entry(arm["Rd1"], arm["Rd2"]).split("{", 1)[1].rsplit("}", 1)[0].split()):
                    raise ValueError(f"{child_id}: 0/p outlet is not exactly the resistance entry for Rd1 {arm['Rd1']!r}, Rd2 {arm['Rd2']!r} (read {rd!r})")
            if fan is not None:
                import y_mm
                y_mm.fan_check(y_mm.fan_parse(body), *fan)
        elif re.search(r"\bcodedFixedValue\b", text):
            raise ValueError(f"{child_id}: 0/{field} holds a codedFixedValue entry: only the p outlet of a resistance arm may")


def y_gate_function_objects() -> str:
    """The flux objects only (the per-step series gates 2, 3, 5 and 6 read): inletFlux/outletFlux (orientedSum of phi) and inletP/outletP
    (areaAverage of p). The same OF-13 form as the step1_watcher series' (surfaceFieldValue.C L617-619: the `patch` key), without the
    stopWatcher and the probes at channel coordinates, which do not exist on this mesh."""
    s = ""
    for name, patch, op, fld in (("inletFlux", "inlet", "orientedSum", "phi"), ("outletFlux", "outlet", "orientedSum", "phi"),
                                 ("inletP", "inlet", "areaAverage", "p"), ("outletP", "outlet", "areaAverage", "p")):
        s += (f"    {name}\n    {{\n"
              "        type            surfaceFieldValue;\n"
              "        libs            (\"libfieldFunctionObjects.so\");\n"
              "        writeControl    timeStep;\n"
              "        writeInterval   1;\n"
              "        writeFields     no;\n"
              f"        patch           {patch};\n"
              f"        operation       {op};\n"
              f"        fields          ({fld});\n"
              "    }\n")
    return s


def y_gate_controldict_apply(control: Path, child_id: str, child: dict, series: dict, ext: dict | None) -> None:
    """The write schedule (design rev. 2.2): writeControl runTime, writeInterval = tau1 (the series' write_interval_s), endTime = the series'
    end_time_s, NOT adjustableRunTime (the solver sets its own dt; OF-13 Time.C L1196-1208 writes at the step whose t + dt/2 crosses k tau1 for
    any dt and does not adjust dt; the writeAlign path is OI-80). The main loop has already written these three; this READS THEM BACK from the
    file and refuses any other, and sets purgeWrite 0.
    A PLUG-series restart-test child changes two things (design 2026-10-14-case-symmetric-y-plug.md section 5 item 2): its endTime is the child's own backstop, and RT_A
    (write_every_step) keeps the RT-1 schedule rt1_controldict_apply has just written and read back (timeStep 1, purgeWrite 10); RT_B keeps the runTime schedule
    (= the clot child's) so that its leg-1 stop is not write-aligned. Both carry exactly one stopAfterStep."""
    if ext is None:
        return
    wi = float(child.get("write_interval_s", series["write_interval_s"]))
    et = float(child.get("end_time_s", series["end_time_s"]))
    every_step = "write_every_step" in child
    if y_series_kind(ext) == "wide":
        return y_wide_controldict_apply(control, child_id, child, series, ext, wi, et)
    if every_step:
        replace_entry(control, "endTime", et)
    else:
        replace_entry(control, "writeControl", "runTime")
        replace_entry(control, "writeInterval", wi)
        replace_entry(control, "endTime", et)
        replace_entry(control, "purgeWrite", 0)
    text = re.sub(r"//[^\n]*", "", control.read_text())
    top = text.split("functions", 1)[0]
    got = (re.findall(r"(?m)^\s*writeControl\s+([^;\s]+)\s*;", top), re.findall(r"(?m)^\s*writeInterval\s+([^;\s]+)\s*;", top),
           re.findall(r"(?m)^\s*endTime\s+([^;\s]+)\s*;", top), re.findall(r"(?m)^\s*purgeWrite\s+([^;\s]+)\s*;", top))
    want_wc, want_pw = (["timeStep"], [str(S25_RT1_PURGE_WRITE)]) if every_step else (["runTime"], ["0"])
    want_wi = [1.0] if every_step else [wi]
    if (got[0], got[3]) != (want_wc, want_pw) or [float(v) for v in got[1]] != want_wi or [float(v) for v in got[2]] != [et]:
        raise ValueError(f"{child_id}: Y controlDict writes {got!r}, not {want_wc[0]} / {want_wi[0]!r} / endTime {et!r} / purgeWrite {want_pw[0]}")
    if "adjustableRunTime" in text:
        raise ValueError(f"{child_id}: Y controlDict still carries adjustableRunTime")
    if "stopWatcher" in text or "probesPU" in text or "frames" in text:
        raise ValueError(f"{child_id}: Y controlDict carries a watcher, probe or frame object of the clot series")
    for name in ("inletFlux", "outletFlux", "inletP", "outletP"):
        if len(re.findall(rf"(?m)^\s*{name}\s*\{{", text)) != 1:
            raise ValueError(f"{child_id}: Y controlDict must hold exactly one {name} function object")
    if len(re.findall(r"(?m)^\s*stopAfterStep\s*\{", text)) != (1 if "stop_after_step" in child else 0):
        raise ValueError(f"{child_id}: Y controlDict must hold {'exactly one' if 'stop_after_step' in child else 'no'} stopAfterStep function object")


# =====================================================================================================================================================
# THE Y_MM SERIES (design research/designs/2026-11-09-case-y-mm-clot.md rev. 2 + Amendment 2.1, APPROVED by Alireza 2026-11-09; docket research/investigations/20261109-1436-case-y-mm-clot/).
# One series (Y_MM_SERIES), kind `wide` (the wide path above builds its two clot-solver children, MM_GATE and MM_LT) plus ONE stock-solver child, MM_STEADY (`mm_role` "steady":
# foamRun incompressibleFluid, steadyState SIMPLE; y_mm_build_steady below). What differs from the s262 children, each READ below or REFUSED (no silently inert key):
#   * the drive is a RESISTIVE inlet: p fanPressure (p_in = P - R Q - |U|^2/2), written from the series block `y_mm` through scripts/y_gate/y_mm_units.py (the formula, asserted against
#     every number the design prints) and scripts/y_gate/y_mm.py (the entry and its read-back); no child carries inlet_pressure_m2_s2;
#   * AMENDMENT 3 (D1, docket 20261110-1700): the STEADY child's inlet is a VELOCITY (U fixedValue uniform (v_bar 0 0), p zeroGradient: Y_MM_STEADY_BCS, y_mm_steady_fields), because the fanPressure steady diverged;
#     the gate and the lt keep the fanPressure inlet; the MM_GATE hold is 3 t_tr (Amendment 3.1 C1);
#   * the momentum divergence schemes are `bounded Gauss limitedLinearV 1` (y_mm.apply_schemes), the written fvSchemes read back;
#   * the material is the design's section 2 in simulation units (every child number is compared with the units module's derivation), time_scale 0.6662, permeabilityFloor 1e-20;
#   * two more function objects (magSqrU, inletU2) that make the boundary identity of gate G4 measurable from stock instruments;
#   * the mesh is the lengthened YS794 (constant/yGate/mm_*; scripts/y_gate/y_mm_mesh.py), verified here against the pinned f = 1 dictionary.
# =====================================================================================================================================================
Y_MM_BLOCK_KEYS = ("units", "drive", "material_phys", "momentum_scheme", "permeability_floor_m2", "mesh_lengthening")
Y_MM_UNITS_KEYS = ("D0_phys_m", "v_bar_phys_m_s", "D0_sim_m", "v_bar_sim_m_s", "rho_phys_kg_m3", "rho_sim_kg_m3", "mu_phys_pa_s", "depth_sim_m", "clot_length_phys_m")
Y_MM_DRIVE_KEYS = ("P_star_phys_pa", "dP_dom_phys_pa", "dynamic_head_phys_pa")
Y_MM_MATERIAL_KEYS = ("G0_phys_pa", "E1_phys_pa", "E2_phys_pa", "k_phys_m2", "Gc_phys_j_m2", "tau_v_phys_s", "network_release_phys_s", "mu_pore_phys_pa_s")
Y_MM_LENGTHENING_KEYS = ("source_blockMeshDict", "source_blockMeshDict_sha256", "parent_D0", "outlet_extra_D0")
# OI-160 h/2h (design research/designs/2026-12-11-case-oi160-h-2h.md Rev 3; DECISIONS D1, D2 of docket research/investigations/20261211-1750-case-oi160-h-2h/): series y_mca_2h is y_mca on the
# coarsened dictionary (y_mca_mesh.coarsen: every hex count n -> ceil(n/2)). These keys are read ONLY there and refused everywhere else (the s1x_combination_refusal pattern):
#   y_mm.mesh_coarsening {source_blockMeshDict (the pinned lengthened L914), its sha256, factor}: verify_pair(h1 -> L914), then verify_coarse(L914 -> 2h), conformal and shape_gate on the 2h text;
#   interface_cells_floor (series): the eps/h floor, 2.0 on y_mca_2h (D1: eps 3 um kept on h 1.5 um), 4.0 on every other series (which may not carry the key);
#   oi160_pool (series) {slot_1 .. slot_4: an h child id or null}: a 2h clot child names its h twin in twin_of_child, which must be a FILLED slot; a null slot is refused-until-filled;
#   fluid_max_delta_t_table (child) {file, sha256, source_run}: OF-13's fluidMaxDeltaT (libfluidSolver, fluidMaxDeltaT.C L60-120) with maxCo 1e3 and the table read from that file.
Y_MM_COARSE_SERIES = ("y_mca_2h",)
Y_MM_COARSENING_KEYS = ("source_blockMeshDict", "source_blockMeshDict_sha256", "factor")
INTERFACE_CELLS_FLOOR_KEY = "interface_cells_floor"
INTERFACE_CELLS_FLOOR_DEFAULT = 4.0
INTERFACE_CELLS_FLOOR = {"y_mca_2h": 2.0}         # D1 (Alireza 2026-12-11, "Keep eps 3 um"): the only waiver; G1 (scripts/oi160_read.py g1) guards it
OI160_POOL_KEY = "oi160_pool"
OI160_POOL_SLOTS = ("slot_1", "slot_2", "slot_3", "slot_4")
OI160_TWIN_KEY = "twin_of_child"
FMDT_KEY = "fluid_max_delta_t_table"
FMDT_KEYS = ("file", "sha256", "source_run")
FMDT_OBJECT = "dtReplay"
FMDT_CASE_FILE = "constant/fluidMaxDeltaTTable"
FMDT_MAX_CO = 1e3          # design R2.1.3: maxCo/CoNum x deltaT is then 2000 x dtFluidCo, so only the table can bind
# a 2h twin differs from its h twin ONLY in these (design R3.2: "every physics key of that _E child"); everything else, physics and step control, is compared key by key
OI160_TWIN_FREE = {"series", "child_id", "mm_seed_child", "role", "expectation", OI160_TWIN_KEY, FMDT_KEY, "tear_layer_width_m"}      # tear_layer_width_m: S50 D-b (1), the option arm of each mesh (s50_tear_layer_refusal holds its value)
# S50 D-b (1) (design 2026-12-15-S50 rev. 2.2 section 9: "a second arm per mesh (the first-step cap, as H_P and 2H_P)"; OI-160 D10): the step-1 cap is read on an lt child of y_mca too (H_P's form, Route A
# docket 20261213-1341-oi160-l1 CASE_SPEC: E's case with the 2H_P cap block and its pinned table, nothing else). twin_of_child stays coarse-only.
FMDT_SERIES = Y_MM_COARSE_SERIES + ("y_mca",)


def interface_cells_floor(name: str, series: dict) -> float:
    """the eps/h floor of the series: INTERFACE_CELLS_FLOOR[name] there (the key must say exactly that), 4.0 elsewhere (the key refused: silently inert or a second waiver)."""
    if name not in INTERFACE_CELLS_FLOOR:
        if INTERFACE_CELLS_FLOOR_KEY in series:
            raise ValueError(f"series {name}: {INTERFACE_CELLS_FLOOR_KEY} is read only on the series {sorted(INTERFACE_CELLS_FLOOR)} (DECISIONS D1 of docket 20261211-1750); here it would waive the 4-cell floor a second time")
        return INTERFACE_CELLS_FLOOR_DEFAULT
    if series.get(INTERFACE_CELLS_FLOOR_KEY) != INTERFACE_CELLS_FLOOR[name]:
        raise ValueError(f"series {name}: {INTERFACE_CELLS_FLOOR_KEY} {series.get(INTERFACE_CELLS_FLOOR_KEY)!r} must be {INTERFACE_CELLS_FLOOR[name]} (D1), no other value")
    return INTERFACE_CELLS_FLOOR[name]


def oi160_series_refusal(name: str, series: dict) -> None:
    """interface_cells_floor and oi160_pool on the series entry: read only on Y_MM_COARSE_SERIES, refused elsewhere; the pool's slots are exactly OI160_POOL_SLOTS, slot_1 filled."""
    interface_cells_floor(name, series)
    if (OI160_POOL_KEY in series) != (name in Y_MM_COARSE_SERIES):
        raise ValueError(f"series {name}: {OI160_POOL_KEY} is " + ("required (design R3.2: the pool slots)" if name in Y_MM_COARSE_SERIES else f"read only on {Y_MM_COARSE_SERIES}; here it would be silently inert"))
    if name not in Y_MM_COARSE_SERIES:
        return
    pool = series[OI160_POOL_KEY]
    if sorted(k for k in pool if not k.startswith("_")) != sorted(OI160_POOL_SLOTS):
        raise ValueError(f"series {name}: {OI160_POOL_KEY} holds {sorted(k for k in pool if not k.startswith('_'))}, it must hold exactly {list(OI160_POOL_SLOTS)}")
    if not isinstance(pool["slot_1"], str):
        raise ValueError(f"series {name}: {OI160_POOL_KEY}.slot_1 must be W86_M22's h child (design R3.2: slot 1 always in)")
    filled = [v for k, v in pool.items() if not k.startswith("_") and v is not None]
    if any(not isinstance(v, str) for v in filled) or len(set(filled)) != len(filled):
        raise ValueError(f"series {name}: {OI160_POOL_KEY} slots must be distinct child ids or null (got {filled})")


def fmdt_rows(text: str) -> list:
    """the (t, dt) rows of a fluidMaxDeltaT table file (an OpenFOAM list of 2-tuples); t strictly increasing, dt > 0, else ValueError"""
    body = re.sub(r"//[^\n]*", "", text).strip()
    if not (body.startswith("(") and body.endswith(")")):
        raise ValueError("the table is not one parenthesised list")
    rows = [(float(a), float(b)) for a, b in re.findall(r"\(\s*(" + FLOAT_RE + r")\s+(" + FLOAT_RE + r")\s*\)", body)]
    if not rows or len(rows) != body.count("(") - 1:
        raise ValueError("the table rows are not (t dt) pairs")
    if any(b[0] <= a[0] for a, b in zip(rows, rows[1:])) or any(not r[1] > 0 for r in rows) or rows[0][0] != 0.0:
        raise ValueError("the table must start at t = 0, with t strictly increasing and dt > 0")
    return rows


def oi160_child_refusal(child: dict, series: dict, by_id: dict) -> None:
    """twin_of_child and fluid_max_delta_t_table: read only on an lt child of Y_MM_COARSE_SERIES; the twin is a FILLED pool slot (its key-by-key equality: scripts/oi160_read.py twins);
    the table file is in the case, has the pinned sha256 and parses (fmdt_rows); its value never exceeds the child's dtMax beyond the clamp (it may only lower dt)."""
    cid, name = child["child_id"], child["series"]
    coarse = name in Y_MM_COARSE_SERIES
    lt = child.get("mm_role") == "lt"
    for key, where in ((OI160_TWIN_KEY, Y_MM_COARSE_SERIES), (FMDT_KEY, FMDT_SERIES)):
        if key in child and not (name in where and lt):
            raise ValueError(f"{cid}: {key} is read only on an lt child of {where} (design 2026-12-11-case-oi160-h-2h R2.1, R3.2; S50 D-b (1)); here it would be silently inert")
    if coarse and lt:
        twin = child.get(OI160_TWIN_KEY)
        slots = {v for k, v in series[OI160_POOL_KEY].items() if not k.startswith("_") and v is not None}
        if twin not in slots:
            raise ValueError(f"{cid}: {OI160_TWIN_KEY} {twin!r} is not a filled {OI160_POOL_KEY} slot {sorted(slots)} (a null slot is refused until it is filled after BATCH 111 returns, design R3.2)")
    # The twin's existence and its key-by-key equality (every key but OI160_TWIN_FREE) are NOT refused here: the dry run mutates the y_mca clot children for its own negatives and patched-generator
    # acceptances, and a 2h twin compared with a mutated h child would answer first. Both are checked on the LIVE controls by scripts/oi160_read.py twins (wired as dry_run oi160_checks).
    if FMDT_KEY in child:
        f = child[FMDT_KEY]
        if not isinstance(f, dict) or sorted(k for k in f if not k.startswith("_")) != sorted(FMDT_KEYS):
            raise ValueError(f"{cid}: {FMDT_KEY} must hold exactly {list(FMDT_KEYS)}")
        path = CASE / f["file"]
        if not path.is_file() or _sha256_file(path) != f["sha256"]:
            raise ValueError(f"{cid}: {FMDT_KEY}.file {f['file']!r} is absent or not the pinned table (sha256 {_sha256_file(path) if path.is_file() else None} != {f['sha256']})")
        rows = fmdt_rows(path.read_text())
        dtm = float(child.get("max_delta_t_s", series["max_delta_t_s"]))
        if max(r[1] for r in rows) > dtm * (1 + 1e-12):
            raise ValueError(f"{cid}: {FMDT_KEY} holds a dt above the child's dtMax {dtm} (the object may only lower dt)")


def fmdt_function_object(child: dict) -> str:
    """OF-13 fluidMaxDeltaT, every keyword its read() takes (fluidMaxDeltaT.C L60-80: maxCo and maxDeltaT, both Function1, no default); the table form of Function1/Table/Table.C L142-160
    (outOfBounds, interpolationScheme) with the file reader of TableReaderNew.C L58-65 (`file`, Foam format, columns (0 1) by default)."""
    # ONE line: no line of the block may begin with maxCo or maxDeltaT, which add_or_replace_entry / replace_entry ((?m)^\s*key\s+, count 1) would take for the top-level keys (build 09: it did)
    return (f"    {FMDT_OBJECT} {{ type fluidMaxDeltaT; libs (\"libfluidSolver.so\"); maxCo {FMDT_MAX_CO:g}; maxDeltaT {{ type table; file \"$FOAM_CASE/{FMDT_CASE_FILE}\"; "
            "outOfBounds clamp; interpolationScheme linear; } }\n")


def fmdt_readback(blocks: dict, child: dict, case_dir) -> None:
    b = blocks.get(FMDT_OBJECT)
    if b is None:
        raise ValueError(f"{child['child_id']}: controlDict lacks {FMDT_OBJECT} although the child names {FMDT_KEY}")
    want = fmdt_function_object(child)
    norm = lambda x: re.sub(r"\s+", " ", x).strip()
    if norm(b) != norm(want[want.index("{") + 1:want.rindex("}")]) or re.search(r"(?m)^\s*(maxCo|maxDeltaT)\s", b):
        raise ValueError(f"{child['child_id']}: {FMDT_OBJECT} reads back as {norm(b)[:160]!r}")
    if case_dir is not None and _sha256_file(Path(case_dir) / FMDT_CASE_FILE) != child[FMDT_KEY]["sha256"]:
        raise ValueError(f"{child['child_id']}: the copied {FMDT_CASE_FILE} is not the pinned table")
Y_MM_ROLES = ("steady", "gate", "lt")
# The dimensionless clot numbers of the LT law and the rupture stretches (design section 2 rows D1 D2 kappa, lambda_c / damage onset: physics 07 #3 and #4; sources 62 p1765, 54 p6). They
# are not scaled by the unit map, so they are held here ONCE and every gate / lt child is compared with them.
Y_MM_DIMENSIONLESS = {"D1": 0.188, "D2": 0.261, "kappa": 0.98}
# S42 (design 2026-11-29-S42 rev. 2 section 4, option A; DECISIONS D2): the tension branch, pinned only on a child that names all three keys: E2t_pa = e2t x the child's G0_sim
# (= 3.2628 E1_pa), D1t, D2t dimensionless (report 02, the isochoric joint fit).
Y_MM_TENSION = {"e2t": 6.5256, "D1t": 0.0883, "D2t": 0.3251}
# OI-123 (S33 case design 4.1): the two rupture stretches are no longer pinned to 1.55 / 1.30; a gate or lt child holds the SOLVER'S OWN rule (y_mm_rupture_stretch_refusal).
# A stock SIMPLE iteration prints about twelve 80-100 byte lines; NOT MEASURED (no returned stock-solver run of this case exists): used only to price MM_STEADY's log.
Y_MM_STEADY_LOG_BYTES_PER_ITERATION = 2000
Y_MM_SEED_KEY = "mm_seed_child"
Y_MM_STEADY_KEYS = ("series", "child_id", "mm_role", "steady", "role", "expectation", "_what_a_failing_run_looks_like", "_every_number_and_its_source")
# the controls keys of a clot-solver child that carry the design's section 2 material, each against the units module's derivation (key -> derived key)
Y_MM_MATERIAL_MAP = (("k0p_m2", "k_sim_m2"), ("time_scale", "time_ratio"))     # Gc_j_m2 is compared with the CHILD's own derivation (y_mm_child_gc)
# the keys by which an lt child may differ from its gate besides the free keys of y_mm_pairs_refusal (S33 case design 4.1): the two rupture stretches and the toughness (physical, and its case-unit derivation);
# the flat-fork tip-tear series (design 2026-11-19-case-fork-tip-tear section 3) adds the stiffness: G0_phys_pa and the LT coefficients it derives (skeleton_law_coeffs: y_mm_child_refusal pins every one of the five numbers)
Y_MM_LT_CLOT_KEYS = frozenset({"network_critical_stretch", "network_damage_onset_stretch", "Gc_phys_j_m2", "Gc_j_m2", "G0_phys_pa", "skeleton_law_coeffs", "k_phys_m2", "k0p_m2", "drive_override"})
# BATCH 111 item 3 (docket research/investigations/20261210-1008-he-three-outcomes/, DESIGN sections 1-2; 56-build.md section 1): the drive of N1, N2 and N3 differs from the series' (P* 7.91 kPa behind R*A 2.247e4 Pa s/m): a child names `drive_override`
# {P_star_phys_pa, RA_phys_pa_s_per_m} and it is admitted ONLY as one of these rows, by value (a row is the drive and the stiffness it was set against), with R*A re-derived so that the OPEN-VESSEL OPERATING POINT of the seed is R13's: the seed
# (MCA_GATE's last write, run 20261112-121136) holds an inlet flow Q = SEED_OPEN_FLOW_RATIO x the recipe's Q0 (y_mm_units.SEED_OPEN_FLOW_RATIO), where R13's reservoir drop P* - R*A v is D_op; a child with another P* and R*A = (P* - D_op)/(v SEED_OPEN_FLOW_RATIO)
# has the same inlet pressure at the seed's state and the same open-fork flow as R13 (the recipe's own R*A = (P* - 181 Pa)/0.344 would shift the open flow by about +1 %: 56-build.md section 1). Each row: (P*, R*A, the 75 % target of the stiffness it is set against, why).
DRIVE_KEY = "drive_override"
Y_DRIVE_ROWS = (
    (2533.4, 6912.3, 2070.0, "N1, R13's twin: P* = 11690 Pa x 7910 / 36500 (drive / G0 = R13's 0.21671), R*A seed-anchored"),
    (2759.8, 7567.3, 2070.0, "N2 and N3: P* = (56.7 - 2 x 18.0) mmHg x 0.133322 = 2.7598 kPa (Sorimachi 2011 Table 1, the good-outcome group mean - 2 SD, source 162 p.44), R*A seed-anchored"),
)


def y_mm_derived(series: dict) -> dict:
    """Every derived number of the series (units map, P, R, material in simulation units) from its `y_mm` block: scripts/y_gate/y_mm_units.derive. Pure arithmetic."""
    import y_mm_units
    return y_mm_units.derive(series["y_mm"])


def y_mm_drive_refusal(child: dict, series: dict) -> None:
    """The drive_override of a clot child (BATCH 111): exactly P_star_phys_pa and RA_phys_pa_s_per_m, finite numbers, equal (1e-9) to a row of Y_DRIVE_ROWS; R*A equal (5e-5) to y_mm_units.seed_anchored_ra(P*) (so a row whose R*A was not
    derived is refused); the child's G0_phys_pa is the fitted G0 of the row's 75 % target at the child's own onset stretch, onset width and tear stretch (y_mm_units.modulus_from_75pct: the row the P* was set against); a cold lt child of the
    series (no restart kind: a restart's dictionaries are its source's)."""
    cid = child["child_id"]
    if DRIVE_KEY not in child:
        return
    if child.get("mm_role") != "lt" or RESTART_KIND_KEY in child or child["series"] not in Y_MM_SERIES:
        raise ValueError(f"{cid}: {DRIVE_KEY} is read only by a cold clot (lt) child of {', '.join(Y_MM_SERIES)}; here it would be silently inert or would change a restart's physics")
    dv = child[DRIVE_KEY]
    if not isinstance(dv, dict) or sorted(k for k in dv if not k.startswith("_")) != ["P_star_phys_pa", "RA_phys_pa_s_per_m"] or not all(_is_number(dv[k]) and math.isfinite(dv[k]) and dv[k] > 0 for k in ("P_star_phys_pa", "RA_phys_pa_s_per_m")):
        raise ValueError(f"{cid}: {DRIVE_KEY} {dv!r} must hold exactly P_star_phys_pa and RA_phys_pa_s_per_m, positive finite numbers")
    import y_mm_units
    row = next((r for r in Y_DRIVE_ROWS if math.isclose(dv["P_star_phys_pa"], r[0], rel_tol=1e-9) and math.isclose(dv["RA_phys_pa_s_per_m"], r[1], rel_tol=1e-9)), None)
    if row is None:
        raise ValueError(f"{cid}: {DRIVE_KEY} (P* {dv['P_star_phys_pa']!r} Pa, R*A {dv['RA_phys_pa_s_per_m']!r} Pa s/m) is not one of the admitted drives {[(r[0], r[1]) for r in Y_DRIVE_ROWS]}; a drive is admitted by name, never interpolated")
    ra = y_mm_units.seed_anchored_ra(dv["P_star_phys_pa"], series["y_mm"])
    if not math.isclose(dv["RA_phys_pa_s_per_m"], ra, rel_tol=5e-5):
        raise ValueError(f"{cid}: {DRIVE_KEY} R*A {dv['RA_phys_pa_s_per_m']!r} Pa s/m is not the seed-anchored value {ra!r} for P* {dv['P_star_phys_pa']!r}: the open-fork flow would differ from R13's")
    want_g0 = y_mm_units.modulus_from_75pct(row[2] * 1e3, child.get("network_damage_onset_stretch"), child.get("network_damage_stretch_scale"), child.get("network_critical_stretch"))
    if not _is_number(child.get("G0_phys_pa")) or not math.isclose(child["G0_phys_pa"], want_g0, rel_tol=1e-12):
        raise ValueError(f"{cid}: {DRIVE_KEY} P* {dv['P_star_phys_pa']!r} is set against the stiffness of the {row[2]} kPa row (G0 {want_g0!r} Pa at its onset stretch, width and tear stretch); the child's G0_phys_pa is {child.get('G0_phys_pa')!r}")


def y_mm_child_drive(child: dict, series: dict, d: dict) -> dict:
    """`d` (y_mm_derived) with the child's own P and R when it names a drive_override (y_mm_units.drive_from_pair: the same unit map, P* and R*A given); `d` itself otherwise (every existing child)."""
    if DRIVE_KEY not in child:
        return d
    import y_mm_units
    u = series["y_mm"]["units"]
    um = {k: d[k] for k in ("length_ratio", "velocity_ratio", "time_ratio", "stress_ratio")}
    return dict(d, **y_mm_units.drive_from_pair(um, child[DRIVE_KEY]["P_star_phys_pa"], child[DRIVE_KEY]["RA_phys_pa_s_per_m"], u["rho_sim_kg_m3"], u["D0_sim_m"], u["depth_sim_m"]))


def y_mm_child_gc(child: dict, series: dict, d: dict) -> float:
    """The child's fracture energy in case units: the series' derivation, or, for an lt child that names `Gc_phys_j_m2`, that value times the SERIES' own ratios (the formula of y_mm_units.derive, the
    same stress and length ratios). Never below the series' value: a lower Gc manufactures damage (the refusal at `Gc_j_m2 is not None` in main()). A gate has no clot, so the key is refused there."""
    cid = child["child_id"]
    if "Gc_phys_j_m2" not in child:
        return d["Gc_sim_j_m2"]
    if child.get("mm_role") != "lt":
        raise ValueError(f"{cid}: Gc_phys_j_m2 is read only for an lt (clot) child; the gate has no clot and the key would be silently inert")
    g = child["Gc_phys_j_m2"]
    base = series["y_mm"]["material_phys"]["Gc_phys_j_m2"]
    if not _is_number(g) or not math.isfinite(g) or g < base:
        raise ValueError(f"{cid}: Gc_phys_j_m2 {g!r} must be a finite number not below the series' {base!r} J/m2 (a lower Gc manufactures damage: the series' physiological value is the floor)")
    return g * d["stress_ratio"] * d["length_ratio"]


def y_mm_child_material(child: dict, series: dict, d: dict) -> dict:
    """The child's stiffness in case units (G0_sim_pa, E1_sim_pa, E2_sim_pa, over the series' derivation `d`): the series' own numbers, or, for an lt child that names `G0_phys_pa`, y_mm_units.child_material
    at that G0 (E1 = 2 G0, the series' E2/E1, the series' stress ratio). No key: `d` itself (every existing child). The key is refused on a gate (no clot: it would be silently inert) and unless it is a finite number above 0
    (a bool is not one). No upper bound: no source names one (design 2026-11-19-case-fork-tip-tear section 5)."""
    cid = child["child_id"]
    out = d
    if "k_phys_m2" in child:
        # S46 stage 2, permeability branch P2 (design 2026-12-06-S46-stage2-fibre-network-production.md decision 8.3, APPROVED 2026-12-06: "Approve, move permeability (Recommended)"): the child's own matrix permeability, in m2, in place of the series'
        # k_phys_m2; the simulation value is the series' own length-ratio rule (y_mm_units.derive: k_sim = k_phys x length_ratio^2), and the child's k0p_m2 is checked against it (y_mm_child_refusal). An lt child only: a gate has no clot.
        if child.get("mm_role") != "lt":
            raise ValueError(f"{cid}: k_phys_m2 is read only for an lt (clot) child; the gate has no clot and the key would be silently inert")
        k = child["k_phys_m2"]
        if not _is_number(k) or not math.isfinite(k) or not k > 0:
            raise ValueError(f"{cid}: k_phys_m2 {k!r} must be a finite number above 0 (m2)")
        out = dict(out, k_sim_m2=k * d["length_ratio"] ** 2)
    if "G0_phys_pa" not in child:
        return out
    if child.get("mm_role") != "lt":
        raise ValueError(f"{cid}: G0_phys_pa is read only for an lt (clot) child; the gate has no clot and the key would be silently inert")
    g = child["G0_phys_pa"]
    if not _is_number(g) or not g > 0:
        raise ValueError(f"{cid}: G0_phys_pa {g!r} must be a finite number above 0 (Pa)")
    import y_mm_units
    return dict(out, **y_mm_units.child_material(d, series["y_mm"]["material_phys"], g))


def y_mm_rupture_stretch_refusal(cid: str, onset, critical) -> None:
    """The solver's own rule for the two stretches (phaseClotAxisymmetricFluid.C, the damage-law refusals: lc > 1, lf > 1, lc > lf), no other: 1 < onset < critical, both finite numbers. The rule's
    arithmetic must also be representable: pow3(lc) * theta (the tear test) and sqr(lc) (transferB1) overflow beyond lc about 1e102 / 1e154, so the cube is checked (a 1e300 stretch is refused)."""
    for what, v in (("network_damage_onset_stretch", onset), ("network_critical_stretch", critical)):
        if not _is_number(v) or not math.isfinite(v) or not v > 1:
            raise ValueError(f"{cid}: {what} {v!r} must be a finite number above 1 (the solver refuses a stretch at or below 1)")
    if not critical > onset:
        raise ValueError(f"{cid}: network_critical_stretch {critical!r} must exceed network_damage_onset_stretch {onset!r} (the solver refuses it: the progressive law needs lc > lf)")
    try:
        critical ** 3
    except OverflowError:
        raise ValueError(f"{cid}: network_critical_stretch {critical!r}: its cube (the tear test's pow3(lc)) is not representable") from None


def _y_mm_close(a, b, what: str, rel: float = 1e-12) -> None:
    if isinstance(a, bool) or not isinstance(a, (int, float)) or not math.isclose(a, b, rel_tol=rel):
        raise ValueError(f"{what} is {a!r}, the derivation says {b!r} (relative tolerance {rel})")


def y_mca_mesh_series() -> tuple:
    """the series whose mesh is checked by y_mca_mesh (per-daughter outlet rows, the shape gate at the series' own widths); a coarsened series (Y_MM_COARSE_SERIES) is y_mca's L914 with only hex counts
    changed, so it is one of them by construction and carries y_mca's widths (y_mca_mesh_widths). 2026-12-16: it was read from y_mca_mesh.WIDTHS_D0, whose y_mca_2h row the 2026-12-15 retirement deleted
    (check_active_set clause (c)), so a revived y_mca_2h fell to y_mm_mesh.verify_pair (h1 against the coarse text) and every generation was refused."""
    import y_mca_mesh
    return tuple(y_mca_mesh.WIDTHS_D0) + tuple(n for n in Y_MM_COARSE_SERIES if n not in y_mca_mesh.WIDTHS_D0)


def y_mca_mesh_widths(name: str) -> dict:
    """the daughter widths the shape gate holds a y_mca_mesh series to: its own WIDTHS_D0 row, or y_mca's for a coarsened series (verify_coarsened reads the y_mca entry too)"""
    import y_mca_mesh
    return y_mca_mesh.WIDTHS_D0["y_mca" if name in Y_MM_COARSE_SERIES else name]


def y_mm_series_refusal(name: str, series: dict) -> None:
    """The series block `y_mm` and every series key that must agree with it. The design's printed numbers are reproduced by the units module (check_design, to their printed digits) before any
    value is trusted; the lengthened dictionary is verified against the pinned f = 1 dictionary (y_mm_mesh.verify_pair); anything a key would say twice is compared."""
    import y_mm
    import y_mm_mesh
    import y_mm_units
    b = series["y_mm"]
    got = sorted(k for k in b if not k.startswith("_"))
    want_block = Y_MM_BLOCK_KEYS + (("mesh_coarsening",) if name in Y_MM_COARSE_SERIES else ())
    if got != sorted(want_block):
        raise ValueError(f"series {name}: y_mm holds {got}, it must hold exactly {sorted(want_block)} (an extra key would be silently inert, a missing one has no default)")
    for sub, keys in (("units", Y_MM_UNITS_KEYS), ("drive", Y_MM_DRIVE_KEYS), ("material_phys", Y_MM_MATERIAL_KEYS)):
        have = sorted(k for k in b[sub] if not k.startswith("_"))
        if have != sorted(keys):
            raise ValueError(f"series {name}: y_mm.{sub} holds {have}, it must hold exactly {sorted(keys)}")
        for k in keys:
            if not _is_number(b[sub][k]) or not b[sub][k] > 0:
                raise ValueError(f"series {name}: y_mm.{sub}.{k} {b[sub][k]!r} must be a positive number")
    y_mm_units.self_test()                       # the formula on the design's own inputs, with its four negatives each refused
    d = y_mm_units.derive(b)
    y_mm_units.check_design(d, y_mm_units.SERIES_DESIGN[name])   # every number the series' design prints (section 2) reproduced to its printed digits
    u = b["units"]
    _y_mm_close(series.get("nu_m2_s"), d["nu_sim_m2_s"], f"series {name}: nu_m2_s")
    _y_mm_close(series.get("nu_pore_m2_s"), d["nu_pore_sim_m2_s"], f"series {name}: nu_pore_m2_s")     # S33 F4: the pore fluid's (plasma 1.30 mPa s), not the blood's nu_m2_s
    _y_mm_close(series.get("rho_kg_m3"), u["rho_sim_kg_m3"], f"series {name}: rho_kg_m3")
    y = series["y_gate"]
    _y_mm_close(y["geometry_sim"]["D0_m"], u["D0_sim_m"], f"series {name}: y_gate.geometry_sim.D0_m", 1e-9)
    _y_mm_close(y["geometry_sim"]["depth_m"], u["depth_sim_m"], f"series {name}: y_gate.geometry_sim.depth_m")
    _y_mm_close(y["drive"]["u_mean_sim_m_s"], u["v_bar_sim_m_s"], f"series {name}: y_gate.drive.u_mean_sim_m_s", 1e-9)
    _y_mm_close(series["clot_override"]["length_D0"], u["clot_length_phys_m"] / u["D0_phys_m"], f"series {name}: clot_override.length_D0 (8 mm / 3 mm)", 1e-9)
    if b["momentum_scheme"] != y_mm.MOMENTUM_SCHEME:
        raise ValueError(f"series {name}: y_mm.momentum_scheme {b['momentum_scheme']!r} is not {y_mm.MOMENTUM_SCHEME!r} (06 section 2)")
    fl = b["permeability_floor_m2"]
    if not _is_number(fl) or not 0 < fl <= 1e-2 * d["k_sim_m2"]:
        raise ValueError(f"series {name}: y_mm.permeability_floor_m2 {fl!r} must lie in (0, 1e-2 x k_sim = {1e-2 * d['k_sim_m2']:.3e}] m2: above that the floor would bind in the clot and the drag would be floored (RT08 #6)")
    ml = b["mesh_lengthening"]
    have = sorted(k for k in ml if not k.startswith("_"))
    if have != sorted(Y_MM_LENGTHENING_KEYS):
        raise ValueError(f"series {name}: y_mm.mesh_lengthening holds {have}, it must hold exactly {sorted(Y_MM_LENGTHENING_KEYS)}")
    src = CASE / ml["source_blockMeshDict"]
    if not src.is_file() or _sha256_file(src) != ml["source_blockMeshDict_sha256"]:
        raise ValueError(f"series {name}: y_mm.mesh_lengthening.source_blockMeshDict {ml['source_blockMeshDict']!r} is absent or is not the pinned f = 1 dictionary")
    if name in y_mca_mesh_series():              # the unequal Y: per-daughter outlet rows (y_mm_mesh refuses unequal daughter edges) and the measured-angle shape gate, each daughter at its series' width
        import y_mca_mesh
        widths = y_mca_mesh_widths(name)
        new = (CASE / y["mesh"]["blockMeshDict"]).read_text()
        if name in Y_MM_COARSE_SERIES:      # OI-160: the pinned mesh is the coarsened L914; the lengthening is verified on its source, the coarsening on the pair
            mc = b["mesh_coarsening"]
            if sorted(k for k in mc if not k.startswith("_")) != sorted(Y_MM_COARSENING_KEYS) or mc["factor"] != y_mca_mesh.COARSEN_FACTOR:
                raise ValueError(f"series {name}: y_mm.mesh_coarsening must hold exactly {list(Y_MM_COARSENING_KEYS)} with factor {y_mca_mesh.COARSEN_FACTOR}")
            csrc = CASE / mc["source_blockMeshDict"]
            if not csrc.is_file() or _sha256_file(csrc) != mc["source_blockMeshDict_sha256"]:
                raise ValueError(f"series {name}: y_mm.mesh_coarsening.source_blockMeshDict {mc['source_blockMeshDict']!r} is absent or is not the pinned lengthened dictionary")
            y_mca_mesh.verify_coarse(csrc.read_text(), new)          # only hex counts differ, each ceil(n/2); conformal on every shared edge
            y_mca_mesh.shape_gate(new, widths=widths)
            new = csrc.read_text()
        facts = y_mca_mesh.verify_pair(src.read_text(), new)
        shape = y_mca_mesh.shape_gate(new, widths=widths)
        gs = y["geometry_sim"]
        for j in (1, 2):
            _y_mm_close(gs["axes_deg"][f"d{j}"], y_mca_mesh.DEFLECTIONS_DEG[j], f"series {name}: y_gate.geometry_sim.axes_deg.d{j} (the shape gate's deflection)")
            _y_mm_close(gs[f"d{j}_over_D0"], widths[j], f"series {name}: y_gate.geometry_sim.d{j}_over_D0 (the shape gate's width)")
        extras = facts["outlet_extra_D0"]
    else:
        facts = y_mm_mesh.verify_pair(src.read_text(), (CASE / y["mesh"]["blockMeshDict"]).read_text())     # raises ValueError on any claim of y_mm_mesh.py that fails
        extras = [facts["outlet_extra_D0"]]
    _y_mm_close(facts["parent_D0"], ml["parent_D0"], f"series {name}: the lengthened parent (D0 upstream of the node)", 5e-4)
    for got in extras:
        _y_mm_close(got, ml["outlet_extra_D0"], f"series {name}: the lengthened outlets (D0 added)", 5e-3)
    if series.get("core_shell") or series.get("growth"):
        raise ValueError(f"series {name}: core_shell and growth must be off (homogeneous clot, design section 2)")


def y_mm_pairs_refusal(controls: dict) -> None:
    """The three children of the series against each other: one steady, one gate, one lt; the gate is seeded from the steady and the lt from the gate; the lt differs from the gate ONLY in the
    clot, the run control and the schedule (the same dictionaries otherwise: the state it starts from was made by them)."""
    for name in Y_MM_SERIES:
        kids = [c for c in controls["children"] if c["series"] == name and "restart_source_child" not in c and RESISTANCE_ARM_KEY not in c]      # BATCH 113: the C1 F gate (a clot-free gate with the F arm's outlet; restart_probe_refusal holds it) is a flow check beside the chain, not its gate. A restart probe (the fixed_dt warm-up and its readers included) carries its source's role (restart_probe_refusal makes it equal); it is no fourth child of the chain
        if not kids:
            continue
        by_role = {}
        lts = []
        for c in kids:
            r = c.get("mm_role")
            if r not in Y_MM_ROLES or (r in by_role and r != "lt"):      # S33 (D1, 2026-11-18): a series may hold more than one clot (lt) child; the steady and the gate stay once
                raise ValueError(f"{c['child_id']}: mm_role {r!r} must be one of {Y_MM_ROLES}, steady and gate once per series, lt once or more (got {sorted(by_role)} before it)")
            by_role.setdefault(r, c)
            if r == "lt":
                lts.append(c)
        if sorted(by_role) != sorted(Y_MM_ROLES):
            raise ValueError(f"series {name}: the children hold the roles {sorted(by_role)}, the series is exactly {sorted(Y_MM_ROLES)}")
        if Y_MM_SEED_KEY in by_role["steady"]:
            raise ValueError(f"{by_role['steady']['child_id']}: the steady child starts from nothing; {Y_MM_SEED_KEY} would be silently inert")
        for role, src in (("gate", "steady"), ("lt", "gate")):
            for cc_ in (lts if role == "lt" else [by_role[role]]):
                if cc_.get(Y_MM_SEED_KEY) != by_role[src]["child_id"]:
                    raise ValueError(f"{cc_['child_id']}: {Y_MM_SEED_KEY} {cc_.get(Y_MM_SEED_KEY)!r} must be the {src} child {by_role[src]['child_id']!r} (design Amendment 2.1 #5)")
        free = {"child_id", "mm_role", Y_MM_SEED_KEY, "role", "expectation", "end_time_s", "write_interval_s", "write_schedule", "wall_budget_h", "price_basis", "clot_override", Y_MM_LT_CLOT_LENGTH_KEY, WIDE_CHILD_CAP_KEY,
                "stop_after_step", "solver_library", S26_EPS_KEY, "movie_extra_fields", "max_delta_t_s", OI160_TWIN_KEY, FMDT_KEY, TEAR_LAYER_KEY}   # max_delta_t_s (BATCH 105, W86_CA_DC, design research/designs/2026-12-02-case-b105-w86-followups.md section 2): the step cap is step control like be_accuracy_epsilon, not state: it sets the size of the steps taken from the gate's write (written to controlDict maxDeltaT and read back by y_wide_controldict_apply; priced by y_wide_price; refused above the series' by the key loop of the entry rule); movie_extra_fields (S44, W86_FS): the field list of the movie frames, an output key like the cap (movie_extra_refusal); S26_EPS_KEY (be_accuracy_epsilon; W86_H, BATCH 100, design 2026-11-28-S41-revert-and-W86-half-tolerance.md sec. 2.2): the declared per-step tolerance is step control, not state: it sets the size of the steps taken from the gate's write, and the gate's write is the same state under any value (s26_epsilon_refusal holds its range); the cap is an output-size key, not physics; S37 run 1 (BATCH 95): the 60-step start-up children carry the step stop and (the shipped arm) the s36 library, both run control (y_wide_child_refusal admits solver_library only as s36 beside a stop_after_step)
        g = by_role["gate"]
        for a in lts:        # S33: each clot child differs from its gate only in the free keys plus the two rupture stretches and the toughness (Gc_phys_j_m2 and its derived Gc_j_m2, checked in y_mm_child_refusal)
            own = free | ({"skeleton_law", TEAR_MEASURE_KEY, "delta_t_s"} if a.get("skeleton_law") == S25_FN and RESTART_KIND_KEY not in a else set())      # S46 stage 2 Gate 4 (S48_G4S, S48_G4P, S48_AR): the law, the tear measure and G4P's first deltaT x (1 + 1e-9) are the arm's own; the gate is clot-free, so its state does not depend on them
            diff = sorted(k for k in (set(a) | set(g)) if not k.startswith("_") and k not in own and k not in Y_MM_LT_CLOT_KEYS and a.get(k) != g.get(k))
            if diff:
                raise ValueError(f"{a['child_id']} differs from its gate {g['child_id']} in {diff}: the clot child is the gate with a clot (every physics key equal but the two rupture stretches, the toughness and the stiffness G0_phys_pa with its coefficients, so that the state it starts from was made by the same dictionaries)")


def y_mm_tau_factor(child: dict, series: dict) -> float:
    """1.0 for every child but a probe_arm child whose tau_v_s differs from the series' derivation (B_TV2, the KV rate control): PROBE_ARM_TAU_FACTOR, which probe_arm_refusal holds against its source's tau."""
    return PROBE_ARM_TAU_FACTOR if child.get(RESTART_KIND_KEY) == PROBE_ARM_KIND and child.get("tau_v_s") != series["y_mm"]["material_phys"]["tau_v_phys_s"] else 1.0


Y_MM_LT_CLOT_OVERRIDE_KEYS = ("width_D0", "length_D0")      # the stadium's two free numbers on an lt child (design 2026-11-25-case-smaller-clot section 6); the front, shift and anchors stay the series'
Y_MM_LT_CLOT_LENGTH_KEY = "clot_length_phys_m"                 # the child's own physical length (m), pinned to its length_D0 as the series' units line pins the series' (y_mm_series_refusal)


def y_mm_lt_clot_refusal(child: dict, series: dict) -> None:
    """An lt child plants the series' stadium unless it carries a `clot_override` of EXACTLY width_D0 and length_D0 (design 2026-11-25-case-smaller-clot section 6; the merge in the geometry stage
    lets a child's keys win, y_wide_floors then runs the ROW RULE on the merged clot). Width: inside (the widest daughter / D0, 1), so the clot is wider than a daughter and narrower than the parent;
    length: above the width (the stadium's two caps). The length is pinned to the units the way the series' is: the child's `clot_length_phys_m` (beside the override, so the override keeps its two
    keys) must equal length_D0 x D0_phys_m (1e-9). A child WITHOUT an override takes the series' stadium and may not carry `clot_length_phys_m` (it would be silently inert)."""
    cid = child["child_id"]
    if "clot_override" not in child:
        if Y_MM_LT_CLOT_LENGTH_KEY in child:
            raise ValueError(f"{cid}: {Y_MM_LT_CLOT_LENGTH_KEY} is read only beside a clot_override (the pin of its length_D0 against the units); without one the key would be silently inert")
        return
    co = child["clot_override"]
    if not isinstance(co, dict):
        raise ValueError(f"{cid}: clot_override {co!r} must be an object holding exactly {list(Y_MM_LT_CLOT_OVERRIDE_KEYS)}")
    got = sorted(k for k in co if not k.startswith("_"))
    if got != sorted(Y_MM_LT_CLOT_OVERRIDE_KEYS):
        raise ValueError(f"{cid}: an lt child's clot_override holds {got}, it must hold exactly {list(Y_MM_LT_CLOT_OVERRIDE_KEYS)} (the front, the shift and the anchors are the series'; any other key would replace the series' stadium or be silently inert)")
    w, ln = co["width_D0"], co["length_D0"]
    for k, v in (("width_D0", w), ("length_D0", ln)):
        if not _is_number(v):
            raise ValueError(f"{cid}: clot_override.{k} {v!r} must be a finite number")
    gs = series["y_gate"]["geometry_sim"]
    daughter = max(gs["d1_over_D0"], gs["d2_over_D0"])
    if not daughter < w < 1.0:
        raise ValueError(f"{cid}: clot_override.width_D0 {w} must lie in ({daughter}, 1) D0: at or below the widest daughter the clot would pass into it, at or above the parent there is no fluid beside it")
    if not ln > w:
        raise ValueError(f"{cid}: clot_override.length_D0 {ln} must exceed width_D0 {w} (a stadium has two caps of radius W/2)")
    u = series["y_mm"]["units"]
    if Y_MM_LT_CLOT_LENGTH_KEY not in child:
        raise ValueError(f"{cid}: a clot_override needs {Y_MM_LT_CLOT_LENGTH_KEY} beside it (the length's pin against the units: length_D0 x {u['D0_phys_m']} m)")
    if not _is_number(child[Y_MM_LT_CLOT_LENGTH_KEY]) or not child[Y_MM_LT_CLOT_LENGTH_KEY] > 0:
        raise ValueError(f"{cid}: {Y_MM_LT_CLOT_LENGTH_KEY} {child[Y_MM_LT_CLOT_LENGTH_KEY]!r} must be a positive number (m)")
    _y_mm_close(ln, child[Y_MM_LT_CLOT_LENGTH_KEY] / u["D0_phys_m"], f"{cid}: clot_override.length_D0 ({Y_MM_LT_CLOT_LENGTH_KEY} / D0)", 1e-9)


def y_mm_child_refusal(child: dict, series: dict) -> None:
    """A clot-solver child of the series (the gate and the lt), on the CONTROLS entry: its role and seed, no per-child inlet pressure (the inlet is the series' fanPressure), the clot as the role says,
    and every material number against the units module's derivation."""
    cid = child["child_id"]
    role = child.get("mm_role")
    if role not in ("gate", "lt"):
        raise ValueError(f"{cid}: mm_role {role!r} must be 'gate' or 'lt' for a clot-solver child of the series {child['series']} (the steady child is built by y_mm_build_steady)")
    if WIDE_CHILD_CAP_KEY in child:
        o = series["y_gate"]["wide"]["output"]
        cap = child[WIDE_CHILD_CAP_KEY]
        if role != "lt":
            raise ValueError(f"{cid}: {WIDE_CHILD_CAP_KEY} is read only for the lt child (DECISIONS D3); the {role} child keeps the series' {o['child_cap_gib']} GiB")
        ceiling = Y_MM_LT_CAP_GIB[child["series"]]
        if not _is_number(cap) or not o["child_cap_gib"] < cap <= ceiling + 1e-12:
            raise ValueError(f"{cid}: {WIDE_CHILD_CAP_KEY} {cap!r} must lie in ({o['child_cap_gib']}, {ceiling}] GiB (the lt child's cap of the series {child['series']}: y_mm DECISIONS D3, y_mca design 2026-11-12 Amendment 1.1)")
    if "inlet_pressure_m2_s2" in child or "steady" in child:
        raise ValueError(f"{cid}: inlet_pressure_m2_s2 / steady are not keys of a clot-solver child of {child['series']}: the inlet is the series' fanPressure (y_mm.drive); here the key would be silently inert or would override it")
    if not isinstance(child.get(Y_MM_SEED_KEY), str) or not child[Y_MM_SEED_KEY]:
        raise ValueError(f"{cid}: {Y_MM_SEED_KEY} must name the child whose last state seeds this one (design Amendment 2.1 #5)")
    if role == "gate" and child.get("clot_override") != {"shape": "none"}:
        raise ValueError(f"{cid}: the gate is clot-free: clot_override must be {{\"shape\": \"none\"}} (got {child.get('clot_override')!r})")
    if role == "lt":
        y_mm_lt_clot_refusal(child, series)
        y_mm_drive_refusal(child, series)
    elif DRIVE_KEY in child:
        raise ValueError(f"{cid}: {DRIVE_KEY} is read only for an lt child; the {role} child has the series' drive and the key would be silently inert")
    elif Y_MM_LT_CLOT_LENGTH_KEY in child:
        raise ValueError(f"{cid}: {Y_MM_LT_CLOT_LENGTH_KEY} is read only for an lt child; the gate is clot-free and the key would be silently inert")
    d = y_mm_derived(series)
    dm = y_mm_child_material(child, series, d)      # the child's own stiffness: the series' unless it names G0_phys_pa (refused first on a gate)
    own = "the child's own G0_phys_pa" if "G0_phys_pa" in child else "the series' derivation (a child that wants another stiffness names G0_phys_pa)"
    arm46 = child.get(RESTART_KIND_KEY) in (S46_ARM_KIND, S48_ARM_KIND)      # a Gate 3 arm (and a BATCH 109 arm: s48_arm_refusal holds its row) names its own law and kappa (s46_arm_refusal holds the row against the source's)
    fn_cold = child.get("skeleton_law") == S25_FN and RESTART_KIND_KEY not in child      # S46 stage 2 Gate 4 (S48_G4S, S48_G4P) and rule 4.2 (S48_AR): the fibre-network law from rest, kappa 0.33 and the tear measure `total` (design 10.2)
    if child.get("skeleton_law") != S25_LT and not (arm46 and child.get("skeleton_law") == S25_FN) and not fn_cold:
        raise ValueError(f"{cid}: skeleton_law {child.get('skeleton_law')!r} must be {S25_LT} (the LT law of source 128, design section 2)")
    if fn_cold and (child.get("skeleton_law_coeffs", {}).get("kappa") != S46_KAPPA_ARM or child.get(TEAR_MEASURE_KEY) != "total" or role != "lt"):
        raise ValueError(f"{cid}: a cold-start child of skeleton_law {S25_FN} is the Gate 4 card (design 10.2): an lt child with skeleton_law_coeffs.kappa {S46_KAPPA_ARM} and {TEAR_MEASURE_KEY} total; got kappa {child.get('skeleton_law_coeffs', {}).get('kappa')!r}, {TEAR_MEASURE_KEY} {child.get(TEAR_MEASURE_KEY)!r}, mm_role {role!r}")
    for ck, dk in Y_MM_MATERIAL_MAP:
        _y_mm_close(child.get(ck), dm[dk], f"{cid}: {ck}" + (" (the child's own k_phys_m2 x the series' length ratio squared)" if ck == "k0p_m2" and "k_phys_m2" in child else ""))
    _y_mm_close(child.get("Gc_j_m2"), y_mm_child_gc(child, series, d), f"{cid}: Gc_j_m2 (the child's own derivation: the series' Gc_phys_j_m2, or the child's, times the series' stress and length ratios)")
    _y_mm_close(child.get("tau_v_s"), series["y_mm"]["material_phys"]["tau_v_phys_s"] * y_mm_tau_factor(child, series), f"{cid}: tau_v_s (physical seconds; the dictionary carries tau x time_scale)")
    _y_mm_close(child.get("network_release_time_s"), series["y_mm"]["material_phys"]["network_release_phys_s"], f"{cid}: network_release_time_s (physical seconds)")
    c = child.get("skeleton_law_coeffs", {})
    _y_mm_close(c.get("E1_pa"), dm["E1_sim_pa"], f"{cid}: skeleton_law_coeffs.E1_pa ({own})")
    _y_mm_close(c.get("E2_pa"), dm["E2_sim_pa"], f"{cid}: skeleton_law_coeffs.E2_pa ({own})")
    _y_mm_close(0.5 * c["E1_pa"], dm["G0_sim_pa"], f"{cid}: G = E1/2 (the solver refuses any other G; {own})")
    for k in ("D1", "D2") if (arm46 or fn_cold) else ("D1", "D2", "kappa"):      # an s46_arm child (and a cold fibre-network child: kappa held above)'s kappa is its arm's (0.98 or 0.33: s46_arm_refusal)
        _y_mm_close(c.get(k), Y_MM_DIMENSIONLESS[k], f"{cid}: skeleton_law_coeffs.{k}")
    if all(ck in c for ck, _dk in S42_LT_TENSION):
        _y_mm_close(c["E2t_pa"], Y_MM_TENSION["e2t"] * dm["G0_sim_pa"], f"{cid}: skeleton_law_coeffs.E2t_pa (S42: {Y_MM_TENSION['e2t']} x G0_sim; {own})")
        for k in ("D1t", "D2t"):
            _y_mm_close(c[k], Y_MM_TENSION[k], f"{cid}: skeleton_law_coeffs.{k} (S42 option A)")
    y_mm_rupture_stretch_refusal(cid, child.get("network_damage_onset_stretch"), child.get("network_critical_stretch"))


def y_mm_steady_child_refusal(child: dict, series: dict) -> None:
    """MM_STEADY's controls entry: exactly Y_MM_STEADY_KEYS (every other key is refused: a stock-solver case reads none of the clot keys), the `steady` block exactly y_mm.STEADY_KEYS with
    sane values, a wall budget of whole seconds inside one session."""
    import y_mm
    cid = child["child_id"]
    if child["series"] not in Y_MM_SERIES:
        raise ValueError(f"{cid}: mm_role is read only by the series {', '.join(Y_MM_SERIES)}; here it would be silently inert")
    stray = sorted(k for k in child if not k.startswith("_") and k not in Y_MM_STEADY_KEYS)
    miss = sorted(k for k in Y_MM_STEADY_KEYS if k not in child)
    if stray or miss or child["mm_role"] != "steady":
        raise ValueError(f"{cid}: the steady child holds exactly {list(Y_MM_STEADY_KEYS)} (stray {stray}, missing {miss}): a stock solver reads none of the clot keys, so any other key would be silently inert")
    steady_block_refusal(cid, child["steady"])


def steady_block_refusal(cid: str, s: dict) -> None:
    """The `steady` block of a stock-solver child (y_mm.STEADY_KEYS), MOVED unchanged out of y_mm_steady_child_refusal so that the ax_ret steady child is held to the same values."""
    import y_mm
    have = sorted(k for k in s if not k.startswith("_"))
    if have != sorted(y_mm.STEADY_KEYS):
        raise ValueError(f"{cid}: steady holds {have}, it must hold exactly {sorted(y_mm.STEADY_KEYS)}")
    for k in ("iteration_cap", "write_every_iterations", "purge_write", "n_non_orthogonal_correctors"):
        if not _plain_int(s[k]) or s[k] < (0 if k == "n_non_orthogonal_correctors" else 1):
            raise ValueError(f"{cid}: steady.{k} {s[k]!r} must be an integer >= {0 if k == 'n_non_orthogonal_correctors' else 1}")
    if s["iteration_cap"] < 100 or s["write_every_iterations"] > s["iteration_cap"]:
        raise ValueError(f"{cid}: steady.iteration_cap {s['iteration_cap']} must be >= 100 and not below write_every_iterations {s['write_every_iterations']}")
    if not (_is_number(s["relax_U"]) and 0 < s["relax_U"] <= 1):
        raise ValueError(f"{cid}: steady.relax_U {s['relax_U']!r} must lie in (0, 1]")
    if not (_is_number(s["residual_control"]) and 0 < s["residual_control"] <= 1e-3):
        raise ValueError(f"{cid}: steady.residual_control {s['residual_control']!r} must lie in (0, 1e-3] (gate G1 reads initial residuals < 1e-6)")
    wh = s["wall_budget_h"]
    if isinstance(wh, bool) or not isinstance(wh, (int, float)) or not 0 < wh <= 11.0 or abs(wh * 3600.0 - round(wh * 3600.0)) > 1e-6:
        raise ValueError(f"{cid}: steady.wall_budget_h {wh!r} must be in (0, 11] h and a whole number of seconds (stopAtClockTime reads an integer)")


def y_mm_steady_price(child: dict, series: dict, cells: int) -> dict:
    """What MM_STEADY returns: the kept time directories (purge_write + 1: OpenFOAM keeps purge_write and the one being written) at the UPPER size of one full write of the clot solver (a stock
    directory holds U, p and phi only, so it is far smaller: the bound is generous on purpose; returned run 20261015 / the B85 S1 tar, output.full_bytes at output.ref_cells), plus the log
    (Y_MM_STEADY_LOG_BYTES_PER_ITERATION, not measured) and the function-object tables."""
    o = series["y_gate"]["wide"]["output"]
    s = child["steady"]
    dirs = s["purge_write"] + 1
    fixed = s["iteration_cap"] * (Y_MM_STEADY_LOG_BYTES_PER_ITERATION + o["fo_dat_bytes_per_step"])
    b = dirs * o["full_bytes"] * cells / o["ref_cells"] + fixed
    return {"cells": cells, "kept_time_dirs": dirs, "log_and_dat_bytes": fixed, "bytes": b, "gib": b / GIB, "child_cap_gib": o["child_cap_gib"],
            "form": "steady: (purge_write + 1) time directories at the upper size of one clot-solver full write, plus the log and the function-object tables"}


def y_mm_steady_fields(case: Path, child_id: str, v_bar: float, ext: dict) -> None:
    """0/U and 0/p of the stock steady case (Amendment 3, D1): U fixedValue uniform (v_bar 0 0) at the inlet (v_bar = the series' v_bar_sim, along the parent axis, which must be +x as in y_mm_start's Vs), zeroGradient
    at the outlet, noSlip at the wall; p zeroGradient at the inlet, fixedValue 0 at the outlet, zeroGradient at the wall; through the mural gate's field_boundary(); uniform zero interior (the template's 0.0075 is
    not inherited). Read back from the WRITTEN files by y_gate_readback_fields."""
    ang = ext["geometry_sim"]["axes_deg"]["parent"]
    if ang != 0.0:
        raise ValueError(f"{child_id}: the parent axis is at {ang!r} deg: the steady inlet velocity is written (v_bar 0 0), which is the +x axis only")
    fb = mural_gen.field_boundary
    empties = "    front { type empty; }\n    back { type empty; }"
    shutil.copyfile(TEMPLATE / "0" / "U", case / "0" / "U")
    shutil.copyfile(TEMPLATE / "0" / "p", case / "0" / "p")
    u = (case / "0" / "U").read_text()
    u, n = re.subn(r"internalField\s+uniform\s+\([^)]*\)\s*;", "internalField uniform (0 0 0);", u, count=1)
    if n != 1:
        raise ValueError(f"{child_id}: the template's 0/U has no uniform internalField to zero")
    (case / "0" / "U").write_text(u)
    u_inlet = f"    inlet {{ type fixedValue; value uniform ({float(v_bar)!r} 0 0); }}\n"
    fb(case / "0" / "U", u_inlet + "    outlet { type zeroGradient; }\n    wall { type noSlip; }\n" + empties)
    p_inlet = "    inlet { type zeroGradient; }\n"
    fb(case / "0" / "p", p_inlet + "    outlet { type fixedValue; value uniform 0; }\n    wall { type zeroGradient; }\n" + empties)


def y_mm_build_steady(child: dict, series: dict, ext: dict, cells: int) -> dict:
    """MM_STEADY: a stock `foamRun -solver incompressibleFluid` case on the series' mesh (byte-for-byte dictionary + constant/yGate.json, so Allrun's mesh gate runs on it), the series' nu, the
    velocity inlet (U fixedValue (v_bar 0 0), p zeroGradient: Amendment 3) and limitedLinearV (y_mm.py writes and reads back every dictionary). No clot field, no initialiser. -> the child.json / matrix entry."""
    import y_mm
    cid = child["child_id"]
    s = child["steady"]
    d = y_mm_derived(series)
    case = RUNS / cid
    for sub in ("system", "constant", "0"):
        (case / sub).mkdir(parents=True)
    y_gate_install_mesh(case, ext)
    v_bar = series["y_mm"]["units"]["v_bar_sim_m_s"]
    y_mm_steady_fields(case, cid, v_bar, ext)
    y_gate_readback_fields(case, cid, bcs=Y_MM_STEADY_BCS, inlet_u=v_bar)
    fo = y_gate_function_objects() + y_wide_plane_flux_objects(ext) + y_mm.function_objects()
    budget_s = int(round(float(s["wall_budget_h"]) * 3600.0))
    (case / "system" / "controlDict").write_text(y_mm.steady_controldict(s, fo, budget_s))
    (case / "system" / "fvSchemes").write_text(y_mm.steady_fvschemes())
    (case / "system" / "fvSolution").write_text(y_mm.steady_fvsolution(s))
    (case / "constant" / "physicalProperties").write_text(y_mm.steady_physical_properties(d["nu_sim_m2_s"]))
    (case / "constant" / "momentumTransport").write_text(y_mm.steady_momentum_transport())
    (case / "case.foam").write_text("")
    files = {k: (case / sub / k).read_text() for k, sub in (("controlDict", "system"), ("fvSchemes", "system"), ("fvSolution", "system"), ("physicalProperties", "constant"), ("momentumTransport", "constant"))}
    y_mm.steady_check(files, s, d["nu_sim_m2_s"])
    blocks = controldict_function_blocks(re.sub(r"//[^\n]*", "", files["controlDict"]))
    want = {"wallBudget", "inletFlux", "outletFlux", "inletP", "outletP", *WIDE_ZONE_FLUX_OBJECTS, *y_mm.FO_NAMES}
    if set(blocks) != want:
        raise ValueError(f"{cid}: the steady controlDict declares the function objects {sorted(blocks)}, expected exactly {sorted(want)}")
    y_mm.function_objects_check(blocks)
    price = y_mm_steady_price(child, series, cells)
    if price["bytes"] > price["child_cap_gib"] * GIB:
        raise ValueError(f"{cid}: writes up to {price['gib']:.3f} GiB, over the {price['child_cap_gib']} GiB per-child cap")
    spec = {"child_id": cid, "experiment": "planar_mural_detachment", "series": child["series"], "role": child["role"], "mm_role": "steady", "steady": json.loads(json.dumps(s)),
            "wall_budget_h": float(s["wall_budget_h"]), "nu_m2_s": series["nu_m2_s"], "rho_kg_m3": series["rho_kg_m3"], "mean_velocity_m_s": y_drive(ext)["u_mean_sim_m_s"],
            "y_gate": json.loads(json.dumps(ext)), "non_orthogonal_correctors": int(s["n_non_orthogonal_correctors"]), "write_plan": price,
            "mm": y_mm_child_json(series, d, "steady", None)}
    (case / "child.json").write_text(json.dumps(spec, indent=2) + "\n")
    return spec


def y_mm_child_json(series: dict, d: dict, role: str, seed_child) -> dict:
    """child.json `mm`: what the field copies, the scorer card and the assessor read: the role, the seed, the drive P and R as the gate and the lt write them (the steady child's inlet is a velocity, `inlet` "fixedValue": U (v_bar 0 0), p zeroGradient, Amendment 3; its P and R are the fan the gate will apply), and the units map. NO per-child `inlet_pressure_m2_s2` exists
    for a fanPressure child (RT08 #2): Q0 is MM_GATE's last Q_inlet, written on the scorer card."""
    return {"role": role, "seed_child": seed_child, "inlet": "fixedValue" if role == "steady" else "fanPressure", "P_m2_s2": d["P_m2_s2"], "R_fan_s_per_m3": d["R_fan"], "A_patch_m2": d["A_patch_m2"],
            "v_bar_sim_m_s": series["y_mm"]["units"]["v_bar_sim_m_s"], "v_bar_phys_m_s": series["y_mm"]["units"]["v_bar_phys_m_s"], "t_tr_sim_s": d["t_tr_sim_s"],
            "units": {k: d[k] for k in ("length_ratio", "velocity_ratio", "time_ratio", "stress_ratio")}, "momentum_scheme": series["y_mm"]["momentum_scheme"],
            "permeability_floor_m2": series["y_mm"]["permeability_floor_m2"], "P_star_phys_pa": series["y_mm"]["drive"]["P_star_phys_pa"]}


def y_mm_props_readback(props: Path, child: dict, series: dict) -> None:
    """The WRITTEN phaseClotProperties of a clot-solver child of the series against the units module's derivation: timeScale, networkViscosityTau, networkReleaseTime (the physical seconds x S_t),
    permeabilityFloor (once), G, Gc, k0p, nuPore (S33 F4), and nu / rho (series_plasma_readback holds those two). Read back from the file, not from the expressions that wrote it."""
    cid = child["child_id"]
    d = dict(y_mm_child_material(child, series, y_mm_derived(series)), Gc_sim_j_m2=y_mm_child_gc(child, series, y_mm_derived(series)))      # Gc and G: the child's own derivation (S33 OI-123; the fork series' G0_phys_pa)
    text = re.sub(r"//[^\n]*", "", props.read_text())

    def one(key: str) -> float:
        w = re.findall(rf"(?m)^\s*{key}\s+(?:\[[^\]]*\]\s+)?([^;\s]+)\s*;", text)
        if len(w) != 1:
            raise ValueError(f"{cid}: phaseClotProperties writes {key} {len(w)} times, not once")
        return float(w[0])
    for key, want in (("timeScale", d["time_ratio"]), ("networkViscosityTau", d["tau_v_written_s"] * y_mm_tau_factor(child, series)), ("networkReleaseTime", d["network_release_written_s"]),
                      ("permeabilityFloor", float(series["y_mm"]["permeability_floor_m2"])), ("G", d["G0_sim_pa"]), ("Gc", d["Gc_sim_j_m2"]), ("k0p", d["k_sim_m2"]), ("nuPore", d["nu_pore_sim_m2_s"])):
        _y_mm_close(one(key), want, f"{cid}: phaseClotProperties {key}", 1e-12)


def y_wide_plane_flux_objects(ext: dict) -> str:
    """The two orientedSum(phi) objects on the daughters' plane faceZones (the same text y_wide_function_objects writes first), for a child that has no write sets (MM_STEADY)."""
    s = ""
    for pl in y_wide_planes(ext):
        s += (f"    {pl['flux_object']}\n    {{\n"
              "        type            surfaceFieldValue;\n"
              "        libs            (\"libfieldFunctionObjects.so\");\n"
              "        writeControl    timeStep;\n"
              "        writeInterval   1;\n"
              "        writeFields     no;\n"
              "        faceZone\n        {\n"
              "            type        plane;\n"
              f"            name        {pl['name']};\n"
              f"            point       ({pl['point'][0]:.16g} {pl['point'][1]:.16g} {pl['point'][2]:.16g});\n"
              f"            normal      ({pl['normal'][0]:.16g} {pl['normal'][1]:.16g} {pl['normal'][2]:.16g});\n"
              f"            include     {pl['include']};\n"
              "        }\n"
              "        operation       orientedSum;\n"
              "        fields          (phi);\n"
              "    }\n")
    return s


# =====================================================================================================================================================
# THE AX_RET SERIES (design research/designs/2026-11-19-case-ax-retention.md rev. 3, Route B: a round vessel as a 5 degree wedge; DECISIONS D4, 2026-11-19 17:11, approved by Alireza).
# RELEASE 1 ONLY: one stock-solver child, AX_STEADY (`ax_role` "steady": foamRun incompressibleFluid, steadyState SIMPLE, a Poiseuille inlet), on the wedge mesh of scripts/ax_mesh.py
# (system/blockMeshDict and constant/axGate.json are WRITTEN from the series' `ax_gate` keys; Allrun's blockMesh -> ax_taper.py -> checkMesh -> ax_mesh_gate.py chain is piece 10's).
# What differs from the Y_MM steady child, each READ below or REFUSED (no silently inert key):
#   * the key is `ax_role`, never `mm_role` (assess_case.is_y_mm_child keys on mm_role and would score a wedge case with the planar G1-G5: design section 7 row 3);
#   * every clot role is REFUSED by AX_ROLES_ADMITTED: the clot solver refuses a wedge mesh today (.C L2689 `mesh.nSolutionD() != 2`, and two more sites), a loud refusal at runtime that this
#     generator turns into a refusal at generation. Release 2 widens the tuple in the commit that carries S34 + S35; it is a code state, not a switch;
#   * the series is NOT in Y_MM_SERIES / Y_WIDE_SERIES, so no Y refusal, pin or price ever sees it (every Y child stays byte-identical); the output refusals reach it through ONE view of
#     its own block (ax_wide_view), in the SECOND loop of y_wide_batch_refusal and y_wide_launch_refusal; y_wide_child_refusal is never called on an ax child;
#   * the inlet is fixedProfile (OF-13 fixedProfileFvPatchField.C L30-56: profile, origin, direction required, `value` not), every field on all six patches (inlet, outlet, wall, axis
#     `empty`, front and back `wedge`), through the mural gate's field_boundary().
# =====================================================================================================================================================
AX_SERIES = ("ax_ret",)
AX_ROLES = ("steady", "gate", "seed", "rest", "lt")
AX_ROLES_ADMITTED = ("steady",)      # RELEASE 1. Release 2 widens it to AX_ROLES in the same commit as the S35 solver source (design section 1, piece 0)
AX_SERIES_KEYS = ("ax_gate", "ax", "output")
AX_STEADY_KEYS = ("series", "child_id", "ax_role", "steady", "role", "expectation", "_what_a_failing_run_looks_like", "_every_number_and_its_source")
AX_PATCHES = ("inlet", "outlet", "wall", "axis", "front", "back")
AX_STEADY_BCS = {"U": {"inlet": "fixedProfile", "outlet": "zeroGradient", "wall": "noSlip", "axis": "empty", "front": "wedge", "back": "wedge"},
                 "p": {"inlet": "zeroGradient", "outlet": "fixedValue", "wall": "zeroGradient", "axis": "empty", "front": "wedge", "back": "wedge"}}
AX_FOREIGN_CLOT_KEYS = ("mm_role", "mm_seed_child", "throatProfile", "inlet_pressure_m2_s2", "steady", "wall_shear_rate_1_s", "mean_velocity_m_s", "frame_interval_s", "frame_fields",
                        "s26_smoke_arm", "write_every_step", "restart_from_child", "restart_index", "solver_library", "restart_source_child")
AX_STEADY_PRICE_MAX_GIB = 0.3        # the steady form prices AX_STEADY at 0.208 GiB (an upper bound: the kept directories at the clot solver's write size; a stock U/p/phi directory measured 18.9 MB at 140,250 cells, run 20261112-121136 MCA_STEADY/20000); y_wide_price's log term alone is 0.4826. The design's 0.1 GiB rests on a double cell scaling of 58.4 MB (report 12)
AX_STRETCH_PAIRS = ((1.50, 1.80), (1.30, 1.55))      # the generator's own two admitted pairs (design section 6; y_mm_rupture_stretch_refusal)
AX_SCHEDULE_KEYS = ("end_time_s", "max_delta_t_s", "write_interval_s", "delta_t_s")      # what the pricing view carries from the series (y_wide_price and wide_schedule_refusal read them)


def ax_series_refusal(name: str, series: dict) -> None:
    """The ax series block, on the CONTROLS entry: `ax_gate` (the mesh keys, exactly ax_mesh.KEYS), `ax` (units, drive, material_phys: ax_units derives every sim number from them and the design's
    printed numbers are asserted again), `output` (the shape y_wide_price reads) and the schedule keys the pricing view carries. All three blocks are read ONLY for the ax series: elsewhere
    they would be silently inert. The resolution floors are refusals here (ax_mesh.refusals: each lumen gap >= 3 epsilonC)."""
    is_ax = name in AX_SERIES
    for key in AX_SERIES_KEYS:
        if (key in series) != is_ax:
            raise ValueError(f"series {name}: {key} is " + ("required by the ax series (the generator and the pricing view read it)" if is_ax else
                                                            f"read only for the series {', '.join(AX_SERIES)}; here it would be silently inert"))
    if not is_ax:
        return
    import ax_mesh
    import ax_units
    g = series["ax_gate"]
    geo = ax_mesh.geometry(g)                                  # refuses a missing or an unread key
    problems = ax_mesh.refusals(geo)
    if problems:
        raise ValueError(f"series {name}: ax_gate resolution floor: " + "; ".join(problems))
    counts, patches = ax_mesh.counts(geo["nx"], geo["nr"])
    if counts != ax_mesh.DESIGN_COUNTS or patches != ax_mesh.DESIGN_PATCHES:
        raise ValueError(f"series {name}: ax_gate blocks to {counts} / {patches}, the design pins {ax_mesh.DESIGN_COUNTS} / {ax_mesh.DESIGN_PATCHES} (section 3)")
    sc = series["ax"]
    have = sorted(k for k in sc if not k.startswith("_"))
    if have != ["drive", "material_phys", "units"]:
        raise ValueError(f"series {name}: ax holds {have}, it must hold exactly ['drive', 'material_phys', 'units']")
    ax_units.self_test()                                       # the formula on the design's own inputs, with its negatives each refused
    d = ax_units.derive(sc, g, g["wedge_angle_deg"])
    ax_units.check_design(d, ax_units.SERIES_DESIGN[name])     # every number the design prints (section 5) reproduced to its printed digits
    stray = [k for k in ("rho_kg_m3", "nu_m2_s", "nu_pore_m2_s") if k in series]
    if stray:
        raise ValueError(f"series {name}: {stray} would be a second copy of numbers ax_units.derive owns (ax.units: rho, mu, the unit map); the generic plasma rule would also demand nu_pore equal to nu (series_plasma_refusal). Not declared here.")
    for key in ("core_shell", "growth"):
        if series.get(key) is not False:
            raise ValueError(f"series {name}: {key} must be false (homogeneous parent-filling clot, no growth; design section 6)")
    out = series["output"]
    got = sorted(k for k in out if not k.startswith("_"))
    if got != sorted(WIDE_OUTPUT_KEYS):
        raise ValueError(f"series {name}: output holds {got}, it must hold exactly {sorted(WIDE_OUTPUT_KEYS)} (the keys y_wide_price reads; an extra key would be silently inert)")
    for k in WIDE_OUTPUT_KEYS:
        if not _is_number(out[k]) or not out[k] > 0:
            raise ValueError(f"series {name}: output.{k} {out[k]!r} must be a positive number")
    if out["child_cap_gib"] > 3.0 + 1e-12 or out["batch_cap_gib"] > 8.0 + 1e-12:
        raise ValueError(f"series {name}: output caps {out['child_cap_gib']!r} / {out['batch_cap_gib']!r} GiB exceed the CE's 3.0 per child and 8 per batch")
    if out["movie_upper_bytes"] < out["movie_bytes"]:
        raise ValueError(f"series {name}: output.movie_upper_bytes {out['movie_upper_bytes']!r} is below movie_bytes {out['movie_bytes']!r}")
    if out["ref_cells"] != counts["nCells"]:
        raise ValueError(f"series {name}: output.ref_cells {out['ref_cells']!r} != the mesh's {counts['nCells']} cells (the sizes are stated for this mesh)")
    for k in AX_SCHEDULE_KEYS:
        if not _is_number(series.get(k)) or not series[k] > 0:
            raise ValueError(f"series {name}: {k} {series.get(k)!r} must be a positive number (the pricing view carries it)")
    adjustable_interval_refusal(f"series {name}", series["max_delta_t_s"], [("series write_interval_s", series["write_interval_s"], ())])


def ax_wide_view(series: dict) -> dict:
    """The ONE view of an ax series block that the output pricing reads (design section 10 row 6): exactly `y_gate.wide.output`, `y_gate.mesh.counts.nCells` and the schedule keys
    (max_delta_t_s, write_interval_s, plus end_time_s and delta_t_s, which wide_schedule_refusal reads and the design's list omitted); nothing else. y_wide_price, y_mm_steady_price and
    wide_schedule_refusal take it where they take a Y series' block."""
    import ax_mesh
    g = ax_mesh.geometry(series["ax_gate"])
    return {"y_gate": {"wide": {"output": series["output"]}, "mesh": {"counts": {"nCells": g["n_cells"]}}}, **{k: series[k] for k in AX_SCHEDULE_KEYS}}


def ax_role_refusal(child: dict) -> None:
    """The first look at any child of an ax series: the key is read only there, the role is one of the five, and it is ADMITTED (piece 0). The per-child cap is the series'."""
    cid = child["child_id"]
    if child["series"] not in AX_SERIES:
        raise ValueError(f"{cid}: ax_role is read only by the series {', '.join(AX_SERIES)}; here it would be silently inert")
    role = child.get("ax_role")
    if role not in AX_ROLES:
        raise ValueError(f"{cid}: ax_role {role!r} must be one of {AX_ROLES} (never mm_role: assess_case would route a wedge case to the planar gates)")
    if "child_cap_gib" in child:
        raise ValueError(f"{cid}: child_cap_gib is not a child key of the ax series: the cap is the series' output.child_cap_gib (a per-child key would be read by nothing: silently inert)")
    if role not in AX_ROLES_ADMITTED:
        raise ValueError(f"{cid}: ax_role {role!r} is not admitted (AX_ROLES_ADMITTED = {AX_ROLES_ADMITTED}): the clot solver refuses a wedge mesh until S35 is built (user-applications/"
                         f"phaseClotAxisymmetricFluid .C `mesh.nSolutionD() != 2` and two more sites); release 2 widens the tuple in the commit that carries it")


def ax_steady_child_refusal(child: dict, series: dict) -> None:
    """AX_STEADY's controls entry: exactly AX_STEADY_KEYS (a stock solver reads none of the clot keys: any other key is refused as silently inert) and the `steady` block of
    y_mm.STEADY_KEYS with the Y steady child's own value rules (steady_block_refusal, moved out of y_mm_steady_child_refusal)."""
    ax_role_refusal(child)
    cid = child["child_id"]
    stray = sorted(k for k in child if not k.startswith("_") and k not in AX_STEADY_KEYS)
    miss = sorted(k for k in AX_STEADY_KEYS if k not in child)
    if stray or miss or child["ax_role"] != "steady":
        raise ValueError(f"{cid}: the steady child holds exactly {list(AX_STEADY_KEYS)} (stray {stray}, missing {miss}): a stock solver reads none of the clot keys, so any other key would be silently inert")
    steady_block_refusal(cid, child["steady"])


def ax_child_refusal(child: dict, series: dict) -> None:
    """A CLOT-solver child of the ax series (every role but steady). In release 1 none is admitted: ax_role_refusal refuses it first. The keys below are what release 2's roles may and may not
    carry (design section 6), refused here so that none is silently inert; each has a dry-run negative."""
    ax_role_refusal(child)
    cid, role = child["child_id"], child["ax_role"]
    if role == "steady":
        raise ValueError(f"{cid}: a steady child is refused by ax_steady_child_refusal (its keys are not a clot child's)")
    for key in AX_FOREIGN_CLOT_KEYS:
        if key in child:
            raise ValueError(f"{cid}: {key} is not a key of an ax clot child (the fan is the series' drive, the geometry and the throat are the series', the schedule is write_schedule); here it would be silently inert")
    if "seed_state" in child and role != "seed":
        raise ValueError(f"{cid}: seed_state is read only by the seed role (ax_seed.py); on {role!r} it would be silently inert")
    go = child.get("geometry_override") or {}
    if any(k in go for k in ("nx", "ny")):
        raise ValueError(f"{cid}: geometry_override.nx/ny: the ax block owns the blocking (ax_gate.nx, nr)")
    shape = (child.get("clot_override") or {}).get("shape")
    if shape not in (None, "axial plug", "none"):
        raise ValueError(f"{cid}: clot_override.shape {shape!r} must be 'axial plug' or 'none' (the ax initialiser draws no other)")
    import ax_units
    if "G0_phys_pa" in child and not (_is_number(child["G0_phys_pa"]) and ax_units.G0_RANGE_PA[0] - 1e-9 <= child["G0_phys_pa"] <= ax_units.G0_RANGE_PA[1] + 1e-9):
        raise ValueError(f"{cid}: G0_phys_pa {child['G0_phys_pa']!r} must lie in {ax_units.G0_RANGE_PA} Pa (the sourced range; refused, never clamped)")
    pair = (child.get("network_damage_onset_stretch"), child.get("network_critical_stretch"))
    if pair not in AX_STRETCH_PAIRS:
        raise ValueError(f"{cid}: the stretch pair {pair!r} must be one of {AX_STRETCH_PAIRS}")


def ax_schedule_refusal(child: dict, view: dict) -> None:
    """The schedule half of the wide child rules (wall budget, price_basis, end time, dt keys, write_schedule, the interval rule, the end-time rule), on the ax view; the Y stadium's clot_override
    key test is not part of it (wide_schedule_refusal, stadium False)."""
    wide_schedule_refusal(child, view, stadium=False)


def ax_price(child: dict, series: dict, view: dict, cells: int) -> float:
    """The bytes an ax child returns, by ITS role (design section 10 row 6): AX_STEADY through the steady price (y_mm_steady_price: (purge_write + 1) directories and the log, keyed on the child's
    `steady` block); every clot role through ax_child_refusal, the schedule half, and y_wide_price. y_wide_child_refusal is never called on an ax child (it would demand inlet_pressure_m2_s2)."""
    if child.get("ax_role") == "steady":
        ax_steady_child_refusal(child, series)
        b = y_mm_steady_price(child, view, cells)["bytes"]
        if b > AX_STEADY_PRICE_MAX_GIB * GIB:      # the steady form reads 0.208 GiB; the y_wide_price log term alone reads 0.4826: a dispatch that prices AX_STEADY as a clot child is caught here
            raise ValueError(f"{child['child_id']}: the steady child is priced at {b / GIB:.4f} GiB, over AX_STEADY_PRICE_MAX_GIB = {AX_STEADY_PRICE_MAX_GIB} GiB "
                             f"(the steady form is (purge_write + 1) directories and a 2000 B log line per iteration; pricing it as a clot child reads 0.4826 GiB)")
        return b
    ax_child_refusal(child, series)
    ax_schedule_refusal(child, view)
    return y_wide_price(child, view, cells)["bytes"]


def ax_children_refusal(controls: dict) -> None:
    """Across children: ax_role belongs to the ax series alone; the ax series holds exactly one steady child (release 1; the pair rules of the clot roles are release 2's)."""
    for c in controls["children"]:
        if "ax_role" in c and c["series"] not in AX_SERIES:
            raise ValueError(f"{c['child_id']}: ax_role is read only by the series {', '.join(AX_SERIES)}; this child is in '{c['series']}', where it would be silently inert")
    for name in AX_SERIES:
        roles = [c.get("ax_role") for c in controls["children"] if c["series"] == name]
        if roles.count("steady") > 1:
            raise ValueError(f"series {name}: {roles.count('steady')} steady children; the series holds one")


def ax_steady_fields(case: Path, child_id: str, series: dict) -> None:
    """0/U and 0/p of AX_STEADY (design section 4 table B) through the mural gate's field_boundary(); the six patches of the wedge mesh. Interior uniform zero (the template's 0.0075 is not
    inherited). U inlet: fixedProfile, the Poiseuille profile u(y) = 2 v (1 - y^2 / Rw^2) along (0 1 0), origin 0 (the wedge inlet faces have z = 0 at their centres, so direction . Cf is the
    radius exactly); Rw = R0 cos(half the wedge angle) = the wall faces' y, so that the profile vanishes at the no-slip wall's face centre (R0 would leave a 0.19% slip). OF-13 reads the
    profile as Function1<vector>: polynomial coefficients in INCREASING power (Polynomial1.C convertRead / header), here three vectors."""
    import ax_mesh
    g = series["ax_gate"]
    geo = ax_mesh.geometry(g)
    v = series["ax"]["units"]["v_bar_sim_m_s"]
    rw = geo["Yw"]
    fb = mural_gen.field_boundary
    for f in ("U", "p"):
        shutil.copyfile(TEMPLATE / "0" / f, case / "0" / f)
    u = (case / "0" / "U").read_text()
    u, n = re.subn(r"internalField\s+uniform\s+\([^)]*\)\s*;", "internalField uniform (0 0 0);", u, count=1)
    if n != 1:
        raise ValueError(f"{child_id}: the template's 0/U has no uniform internalField to zero")
    (case / "0" / "U").write_text(u)
    tail = "    axis { type empty; }\n    front { type wedge; }\n    back { type wedge; }"
    fb(case / "0" / "U", f"    inlet {{ type fixedProfile; profile polynomial (({2.0 * v!r} 0 0) (0 0 0) ({-2.0 * v / (rw * rw)!r} 0 0)); direction (0 1 0); origin 0; }}\n"
                         "    outlet { type zeroGradient; }\n    wall { type noSlip; }\n" + tail)
    fb(case / "0" / "p", "    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n    wall { type zeroGradient; }\n" + tail)


def ax_readback_fields(case: Path, child_id: str, series: dict) -> None:
    """Every written 0/ field read back from the FILE: six patches with the table's types (y_gate_readback_fields, the table AX_STEADY_BCS), and the fixedProfile entry's numbers: the three
    coefficient vectors, direction (0 1 0), origin 0, and the profile vanishing at y = Rw."""
    import ax_mesh
    y_gate_readback_fields(case, child_id, bcs=AX_STEADY_BCS)
    rw = ax_mesh.geometry(series["ax_gate"])["Yw"]
    v = series["ax"]["units"]["v_bar_sim_m_s"]
    text = re.sub(r"//[^\n]*", "", (case / "0" / "U").read_text())
    m = re.search(r"inlet\s*\{\s*type\s+fixedProfile\s*;\s*profile\s+polynomial\s*\(\s*\(([^()]*)\)\s*\(([^()]*)\)\s*\(([^()]*)\)\s*\)\s*;\s*direction\s*\(([^()]*)\)\s*;\s*origin\s+([-+0-9.eE]+)\s*;\s*\}", text)
    if m is None:
        raise ValueError(f"{child_id}: 0/U inlet is not `fixedProfile` with `profile polynomial (three vectors); direction (...); origin ...;` (OF-13 fixedProfileFvPatchField.C reads profile, origin, direction)")
    c = [[float(t) for t in grp.split()] for grp in m.groups()[:3]]
    d, o = [float(t) for t in m.group(4).split()], float(m.group(5))
    want = [[2.0 * v, 0.0, 0.0], [0.0, 0.0, 0.0], [-2.0 * v / (rw * rw), 0.0, 0.0]]
    if any(len(r) != 3 for r in c + [d]) or any(not math.isclose(a, b, rel_tol=1e-12, abs_tol=0.0) for r, w in zip(c, want) for a, b in zip(r, w)) or d != [0.0, 1.0, 0.0] or o != 0.0:
        raise ValueError(f"{child_id}: 0/U inlet profile reads back {c!r}, direction {d!r}, origin {o!r}; expected {want!r}, (0 1 0), 0")
    if abs(c[0][0] + c[2][0] * rw * rw) > 1e-12 * abs(c[0][0]):
        raise ValueError(f"{child_id}: the inlet profile does not vanish at the wall face centre y = {rw!r}")


def ax_build_steady(child: dict, series: dict) -> dict:
    """AX_STEADY: a stock `foamRun -solver incompressibleFluid` case on the wedge mesh (system/blockMeshDict and constant/axGate.json written from the series' ax_gate keys), the series' nu, the
    Poiseuille fixedProfile inlet and limitedLinearV (y_mm.py writes and reads back every dictionary). No clot field, no initialiser. -> the child.json / matrix entry."""
    import ax_mesh
    import ax_units
    import y_mm
    cid = child["child_id"]
    s = child["steady"]
    view = ax_wide_view(series)
    cells = view["y_gate"]["mesh"]["counts"]["nCells"]
    g = series["ax_gate"]
    d = ax_units.derive(series["ax"], g, g["wedge_angle_deg"])
    case = RUNS / cid
    for sub in ("system", "constant", "0"):
        (case / sub).mkdir(parents=True)
    (case / "system" / "blockMeshDict").write_text(ax_mesh.wedge_mesh(g))
    marker = ax_mesh.marker(g)
    (case / "constant" / "axGate.json").write_text(json.dumps(marker, indent=1) + "\n")
    ax_steady_fields(case, cid, series)
    ax_readback_fields(case, cid, series)
    fo = y_gate_function_objects()
    budget_s = int(round(float(s["wall_budget_h"]) * 3600.0))
    (case / "system" / "controlDict").write_text(y_mm.steady_controldict(s, fo, budget_s))
    (case / "system" / "fvSchemes").write_text(y_mm.steady_fvschemes())
    (case / "system" / "fvSolution").write_text(y_mm.steady_fvsolution(s))
    (case / "constant" / "physicalProperties").write_text(y_mm.steady_physical_properties(d["nu_sim_m2_s"]))
    (case / "constant" / "momentumTransport").write_text(y_mm.steady_momentum_transport())
    (case / "case.foam").write_text("")
    files = {k: (case / sub / k).read_text() for k, sub in (("controlDict", "system"), ("fvSchemes", "system"), ("fvSolution", "system"), ("physicalProperties", "constant"), ("momentumTransport", "constant"))}
    y_mm.steady_check(files, s, d["nu_sim_m2_s"])
    blocks = controldict_function_blocks(re.sub(r"//[^\n]*", "", files["controlDict"]))
    want = {"wallBudget", "inletFlux", "outletFlux", "inletP", "outletP"}
    if set(blocks) != want:
        raise ValueError(f"{cid}: the steady controlDict declares the function objects {sorted(blocks)}, expected exactly {sorted(want)}")
    price = y_mm_steady_price(child, view, cells)
    if price["bytes"] > price["child_cap_gib"] * GIB:
        raise ValueError(f"{cid}: writes up to {price['gib']:.3f} GiB, over the {price['child_cap_gib']} GiB per-child cap")
    spec = {"child_id": cid, "experiment": "planar_mural_detachment", "series": child["series"], "role": child["role"], "ax_role": "steady", "steady": json.loads(json.dumps(s)),
            "wall_budget_h": float(s["wall_budget_h"]), "nu_m2_s": d["nu_sim_m2_s"], "rho_kg_m3": series["ax"]["units"]["rho_sim_kg_m3"], "mean_velocity_m_s": series["ax"]["units"]["v_bar_sim_m_s"],
            "ax_gate": json.loads(json.dumps(marker)), "non_orthogonal_correctors": int(s["n_non_orthogonal_correctors"]), "write_plan": price,
            "ax": {k: d[k] for k in ("A_patch_m2", "R_fan", "P_m2_s2", "dP_dom_phys_pa", "dynamic_head_phys_pa", "t_tr_sim_s", "Re", "nu_sim_m2_s")}}
    (case / "child.json").write_text(json.dumps(spec, indent=2) + "\n")
    return spec


def whole_count(value, child_id: str, key: str) -> int:
    """An OpenFOAM label (a PIMPLE corrector count) written from a control. A fraction is REFUSED, never truncated:
    int(1.5) was 1, an integer token that no type check downstream can see (solver-engineer 01, docket
    20261019-1345-20261019-b86-launch23-clockbudget). A bool is refused too (int(True) is 1)."""
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not float(value).is_integer():
        raise ValueError(f"{child_id}: {key} {value!r} must be a whole number: OpenFOAM reads it as a label, and "
                         f"truncating it would silently run a different count")
    return int(value)


def main() -> int:
    controls = json.loads(
        (CASE / "constant" / "mainCaseControls.json").read_text()
    )
    if RUNS.exists():
        raise ValueError("runs/ already exists; use a fresh immutable case copy")
    if not TEMPLATE.is_dir():
        raise ValueError(f"missing template: {TEMPLATE}")

    mural_controls = json.loads(
        (MURAL / "constant" / "muralGeometryControls.json").read_text()
    )
    gate_geometry = mural_controls["geometry"]
    gate_clot = mural_controls["clot"]
    coupling = controls["coupling"]
    fixed = controls["material_fixed"]
    growth = controls["growth_parameters"]
    series_spec = controls["series"]
    builtin_control_refusal(controls)
    interval_legacy_pin_refusal(child_ids=[c["child_id"] for c in controls["children"]])   # R5: the closed, content-pinned legacy map, first (count 44 and the sha256 of the canonical map)
    R5_DEFERRED.clear()   # R5's per-child refusals are raised LAST, after every pre-existing check (see R5_DEFERRED)

    # The Allrun must derive its child list from runs/matrix.json. A hard-coded
    # list is what silently skipped two of the finite-strain gate's children in
    # run 20260810-075435.
    allrun = (CASE / "Allrun").read_text()
    if "matrix.json" not in allrun:
        raise ValueError("Allrun must read its child list from runs/matrix.json")

    spec_by_id = {c["child_id"]: c for c in controls["children"]}
    if len(spec_by_id) != len(controls["children"]):
        raise ValueError("duplicate child_id")
    for child_id in spec_by_id:
        if child_id in allrun:
            raise ValueError(
                f"Allrun names the child '{child_id}' literally; it must "
                f"iterate matrix.json instead"
            )

    # Each series must contain what it claims to, or the report describes a
    # different experiment from the one that ran.
    for name, spec in series_spec.items():
        found = sum(1 for c in controls["children"] if c["series"] == name)
        if found != spec["children"]:
            raise ValueError(
                f"series {name} declares {spec['children']} children, found {found}"
            )

    # Wall condition and strength must agree, and -- since run 20260810-212211
    # -- any child that must MEASURE a traction has to carry the adhesion
    # condition, because a fixedValue patch emits no PHASE_CLOT_DEBOND at all.
    cohesive_bound = controls["adhesive_strength"]["upper_bound_pa"]
    for _name, _spec in series_spec.items():
        series_plasma_refusal(_name, _spec)
        y_gate_series_refusal(_name, _spec)
        ax_series_refusal(_name, _spec)
        oi160_series_refusal(_name, _spec)
    fixed_pore_refusal(controls["material_fixed"])
    s25_pairs_refusal(controls)
    # S25 B76-RT: every child's RT-1 keys first (the specific refusals), then the registry that scores them.
    _children_by_id = {c["child_id"]: c for c in controls["children"]}
    for _c in controls["children"]:
        s50_tear_layer_refusal(_c)      # S50: the key's own refusals first (its value, tearIndicatorMin, tearStretchMeasure total, a gate or wedge child), before a pair or stray-key rule answers for it
        s26_colab_check_refusal(_c, series_spec[_c["series"]], _children_by_id)
        rt1_refusal(_c, series_spec[_c["series"]], _children_by_id)
    s25_rt1_pairs_refusal(controls)
    y_rt_pairs_refusal(controls)
    y_plug_verdict_refusal(controls)
    ax_children_refusal(controls)          # ax_ret: ax_role belongs to the ax series alone; one steady child
    y_mm_pairs_refusal(controls)           # Y_MM: one steady, one gate, one lt; the seeds; the lt equals the gate but for the clot, the run control and the schedule
    _wide_prices = y_wide_batch_refusal(controls)         # BATCH 86: the per-child output cap, priced on the generated mesh's cell count (the batch cap is per launch set: y_wide_launch_refusal, after the filter)
    wide_soft_parent_check(_children_by_id)     # design 2026-10-21-case-w281-soft.md: the soft child is W_281 with one variable
    for child in controls["children"]:
        if "ax_role" in child:      # an ax child: refused whole by ax_steady_child_refusal / ax_child_refusal (via y_wide_batch_refusal); no Y or clot-child rule applies to it
            continue
        spec = series_spec[child["series"]]
        welded = spec["wall_condition"] == "fixedValue"
        if child.get("mm_role") == "steady":    # a stock-solver child (Y_MM): refused whole by y_mm_steady_child_refusal (via y_wide_batch_refusal); no clot-child rule applies to it
            continue
        # A PER-CHILD INLET VELOCITY is read only against a series' own
        # flow_axis (the Xu series); anywhere else it would be silently inert
        # while reading as though it set the inlet.
        if "mean_velocity_m_s" in child and not spec.get("flow_axis"):
            raise ValueError(
                f"{child['child_id']}: mean_velocity_m_s is read only when the "
                f"series declares its own flow_axis; series "
                f"'{child['series']}' does not, so it would be silently inert.")
        release_core_exempt_refusal(child, spec)
        if child["series"] in XU_SERIES:
            # Before the S-stage refusals' generic tail and the source-33
            # branch: the Xu series is refused on its own terms, then falls
            # through to the S-stage refusals below like every other child.
            xu_series_refusal(child, spec, cohesive_bound)
        if child["series"] in FREE_SHELL_SERIES:
            free_shell_series_refusal(child, spec)
        frame_output_refusal(child, spec)
        kept_option_refusal(child, bool(spec.get("core_shell")))
        s22_key_refusal(child)
        s23_key_refusal(child)
        s25_time_scale_refusal(child)
        s25_skeleton_law_refusal(child, spec)
        s26_epsilon_refusal(child)
        s25_5a_refusal(child, spec)
        y_gate_child_refusal(child, spec)
        s23_build_refusal(child)

        # Only the cohesive-tear series may set its own toughness, and it is
        # explicitly a SWEEP that reports how far below physiology it had to
        # go. Anywhere else a per-child Gc is a silent change to the material
        # under a published result -- and in the source-33 child it would be
        # the difference between reproducing a mechanism and manufacturing
        # one.
        if child.get("Gc_j_m2") is not None and child["series"] not in ("cohesive_tear",) + S25_5A_SERIES + Y_GATE_SERIES:
            raise ValueError(
                f"{child['child_id']}: only the cohesive_tear series and the S25 5a series (Gc in S25's units) may "
                f"override Gc; this child is in '{child['series']}'. If the "
                f"intent is to make something fail, that is tuning the answer, "
                f"not modelling it."
            )
        if "G0_phys_pa" in child and child["series"] not in Y_MM_SERIES:      # fork tip-tear series (design 2026-11-19 section 5): only y_mm_child_material reads the key, and only for a Y_MM clot child
            raise ValueError(f"{child['child_id']}: G0_phys_pa is read only by the series {', '.join(Y_MM_SERIES)} (y_mm_child_material); this child is in '{child['series']}', where the key would be silently inert")

        # THE CORE/SHELL SERIES. Every check here is a way its central claim --
        # "the core cannot fail, so what fails is the shell" -- can be
        # silently undone by a dictionary edit.
        # The stage-3 series ARE source-33 children -- same material, same
        # operating point, same core/shell claim -- so they must clear the same
        # eight checks. Listing them here rather than giving them a branch of
        # their own is deliberate: a separate branch is how a series quietly
        # acquires weaker validation than the one it was copied from.
        # THE XU SERIES was refused on its own terms above (xu_series_refusal,
        # which carries every source-33 check that applies to a clot that does
        # not grow) and has now cleared the S-stage refusals; the generic
        # tail below is for breakable demonstration bonds and would refuse
        # its unbreakable one for the wrong reason.
        if child["series"] in XU_SERIES:
            continue
        if child["series"] == "throat_embolus":
            if welded:
                raise ValueError(
                    f"{child['child_id']}: must use clotWallAdhesion. A "
                    f"fixedValue patch emits no PHASE_CLOT_DEBOND, so the run "
                    f"could not PROVE the wall held -- and that is the control "
                    f"on the whole experiment."
                )
            # THE PREMISE OF THIS GUARD WAS FALSIFIED ON 2026-08-24, AND IT
            # IS NARROWED RATHER THAN REMOVED.
            #
            # It was written because a breakable bond was believed to CAUSE
            # the whole-body sliding that was rejected. Offline analysis of run
            # 20260824-220555 measured that sliding happening with an
            # UNBREAKABLE bond: adhesiveStrength 1e9 Pa, debondedFaces = 0 at
            # every one of ~15000 steps, bonded faces 55-94 all forty still
            # intact at 12 ms -- and the clot standing over the wound still
            # fell from 1093 cells to 6, its height over the footprint
            # collapsing 34 -> 2 cells between 6 and 7 ms. Whatever moved the
            # clot, the bond strength was not it, so refusing a breakable bond
            # does not protect against the thing this guard names.
            #
            # WHAT STILL NEEDS PROTECTING is a child that claims a detachment
            # while having no anchor at all: there a low strength really would
            # produce departure for the wrong reason, and it would be
            # indistinguishable from the real one. So the exemption is gated on
            # the child actually CARRYING an anchor -- the carrier hold
            # specifically, since a momentum penalty alone cannot reach the
            # flux that moves c -- and on nothing else. A child that lowers the
            # strength without one is refused exactly as before.
            anchored = (
                bool(True)
                and int(child.get("bond_hold_dilation", -1)) >= 0
            )
            if (
                child["adhesive_strength_pa"]
                != spec["unbreakable_strength_pa"]
                and not anchored
            ):
                raise ValueError(
                    f"{child['child_id']}: must be unbreakable at "
                    f"{spec['unbreakable_strength_pa']} Pa unless the child "
                    f"carries the bond-gated carrier hold (bond_hold_carrier "
                    f"with bond_hold_dilation >= 0). Without an anchor a "
                    f"breakable bond reproduces the whole-body sliding that was "
                    f"rejected -- though run 20260824-220555 showed the "
                    f"ANCHOR, not the strength, was the real cause."
                )
            if not spec.get("core_shell") and not spec.get("core_shell_waiver"):
                raise ValueError(
                    f"{child['child_id']}: the series must set core_shell "
                    f"true, or the solver runs one material and the core that "
                    f"is supposed to survive does not exist. A series that "
                    f"genuinely cannot carry a core must say so in "
                    f"core_shell_waiver, with the arithmetic -- silence here "
                    f"reads as an oversight and is treated as one."
                )
            if not spec["growth"]:
                raise ValueError(
                    f"{child['child_id']}: growth must be ON in this series. "
                    f"It exists because the request was to see deformation and "
                    f"detachment AS THE CLOT GROWS."
                )
            if spec.get("core_shell"):
                for key in ("G_core_pa", "k0p_core_m2"):
                    if child.get(key) is None:
                        raise ValueError(
                            f"{child['child_id']}: must declare {key}. A missing "
                            f"core property silently defaults to the shell value, "
                            f"which makes the clot one soft material with no "
                            f"contrast and no mechanism."
                        )
            else:
                # A WAIVED CORE MUST BE DECLARED AND ARGUED, NOT INFERRED FROM
                # AN ABSENT KEY. Run 20260817-210800 refused the semisphere-dome
                # children at the initialiser: a core/shell needs the SHELL
                # ANNULUS to be 3-4 interface widths thick, and on an 8.5 um
                # dome at epsilonC = 3 um, 3*epsilonC = 9 um exceeds the whole
                # radius -- so no core radius works, not even zero. That is a
                # real geometric limit and the honest response is to run the
                # dome homogeneous and say so, not to shrink the core until
                # something passes.
                if not spec.get("core_shell_waiver"):
                    raise ValueError(
                        f"{child['child_id']}: this series has core_shell off "
                        f"and no core_shell_waiver. A source-33 child without a "
                        f"core has given up the series' central claim -- 'the "
                        f"core cannot fail, so what fails is the shell' -- and "
                        f"must say in the controls file WHY, with the arithmetic."
                    )
                for key in ("G_core_pa", "k0p_core_m2"):
                    if child.get(key) is not None:
                        raise ValueError(
                            f"{child['child_id']}: core_shell is waived but "
                            f"{key} is set. The solver would ignore it and the "
                            f"controls file would read as though a core existed."
                        )
            # NO TOUGHNESS CONTRAST, AND THAT IS THE POINT. Source 33 has no
            # fracture toughness anywhere in its model; their shell is dragged
            # off by the flow. A Gc set low enough for AT2 to fire would make
            # the result an artefact of the number chosen, so this series is
            # refused one.
            if child.get("Gc_j_m2") is not None or child.get("Gc_core_j_m2"):
                raise ValueError(
                    f"{child['child_id']}: must NOT declare a toughness. It "
                    f"inherits the physiological {fixed['Gc_j_m2']} J/m2 in "
                    f"both regions. Source 33 has no toughness at all, and a "
                    f"Gc chosen so that the damage criterion fires is the "
                    f"manufactured tear this series was rebuilt to remove."
                )
            # The two contrasts source 33 actually supplies, each checked in
            # the direction their mechanism needs. Skipped -- not weakened --
            # on a child whose core is waived: there is no contrast to check
            # because there is no core, and the waiver above already refused
            # to let that pass silently.
            # INVERSION IS ALWAYS REFUSED. EQUALITY MUST BE DECLARED.
            #
            # The check below used to be `<=`, which refused both. Inversion
            # (core softer than shell) is a genuine error: strain goes as 1/G,
            # so the core would deform more than the shell and source 33's
            # result turns over. Equality is not that -- it is the HOMOGENEOUS
            # ENDPOINT of a shell-stiffness sweep, where the shell has been
            # raised to meet the core and the clot becomes one material. That
            # is the far end of the sweep requested on 2026-09-01, and
            # it is the child that says how much of the behaviour came from
            # the core/shell CONTRAST rather than from the absolute modulus.
            #
            # It still may not happen by accident: a child that lands on
            # equality because someone edited one number and not the other
            # looks exactly like a child that meant it. So equality is allowed
            # only with an explicit declaration, and the controls file has to
            # carry the word.
            if spec.get("core_shell") and child["G_core_pa"] < child["G_pa"]:
                raise ValueError(
                    f"{child['child_id']}: the core must be STIFFER than the "
                    f"shell ({child['G_core_pa']} vs {child['G_pa']} Pa), as "
                    f"in source 33 (40 against 4). Strain goes as 1/G, so a "
                    f"core softer than its shell deforms more and the paper's "
                    f"result inverts."
                )
            if (
                spec.get("core_shell")
                and child["G_core_pa"] == child["G_pa"]
                and not child.get("homogeneous_stiffness_endpoint")
            ):
                raise ValueError(
                    f"{child['child_id']}: core and shell moduli are EQUAL "
                    f"({child['G_pa']} Pa), so this clot has no stiffness "
                    f"contrast and source 33's core/shell mechanism is gone. "
                    f"That is legitimate as the endpoint of a shell-stiffness "
                    f"sweep, but it must be declared: set "
                    f"homogeneous_stiffness_endpoint true on the child and say "
                    f"in _every_number_and_its_source why a homogeneous clot "
                    f"is the intended configuration."
                )
            if spec.get("core_shell") and child["k0p_m2"] <= child["k0p_core_m2"]:
                raise ValueError(
                    f"{child['child_id']}: the shell must be MORE permeable "
                    f"than the core ({child['k0p_m2']} vs "
                    f"{child['k0p_core_m2']} m2), as in source 33 (1e-11 "
                    f"against 1e-14). Their whole permeability result is that "
                    f"the permeable shell is what goes."
                )
            if (
                child.get("growth_rate_multiplier", 1.0) == 1.0
                and not child.get("growth_multiplier_waiver")
            ):
                raise ValueError(
                    f"{child['child_id']}: declare growth_rate_multiplier. At "
                    f"the physiological alpha this clot grows 1.9e-9 m over "
                    f"the run -- a four-hundredth of a cell -- so 'growth is "
                    f"on' would be true and invisible at the same time."
                )
            continue

        if welded and child["adhesive_strength_pa"] is not None:
            raise ValueError(f"{child['child_id']}: welded, but a strength is set")
        if not welded and child["adhesive_strength_pa"] is None:
            raise ValueError(f"{child['child_id']}: adhesive, but no strength")
        if not welded:
            # The demonstration values must stay BELOW the cohesive strength,
            # or the clot tears instead of peeling and the picture shows the
            # wrong failure mode.
            if child["adhesive_strength_pa"] >= cohesive_bound:
                raise ValueError(
                    f"{child['child_id']}: strength at or above the cohesive "
                    f"bound; the clot would tear rather than peel"
                )

    # S28 R5: the restart probes, AFTER the wide child rules AND every child's own key rules above (presence, validity, then
    # consistency: a source's own defect, or a key's bad value, is refused as itself, not as a probe or an arm row that no longer equals it)
    for _c in controls["children"]:
        restart_probe_refusal(_c, series_spec[_c["series"]], _children_by_id)

    if fixed["Gc_j_m2"] > 100.0:
        raise ValueError(
            "the main case restores the PHYSIOLOGICAL Gc; an unreachable value "
            "would exclude cohesive failure by construction"
        )

    # S26 (CE ruling 2026-10-17): the live library refuses every coupling but blockCoupled. LAST, so every refusal above
    # still fires for its own reason first.
    for child in controls["children"]:
        if child.get("mm_role") != "steady" and "ax_role" not in child:      # the stock steady children have no momentum_pressure_coupling to name
            s26_coupling_refusal(child)
        oi160_child_refusal(child, series_spec[child["series"]], spec_by_id)      # twin_of_child, fluid_max_delta_t_table (OI-160 h/2h)

    # SERIES FILTER, for debugging turnaround.
    #
    # The full matrix is 19 children and about three and a half hours. The
    # transport behaviour is being iterated on right now and lives entirely in
    # the three demonstration children, which cost about twenty minutes. The
    # filter is a COMMAND-LINE argument rather than a controls edit, so a
    # partial run can never be mistaken for the full one: the controls file on
    # disk is unchanged, and the matrix records what was actually built.
    #
    # Validation above runs against the WHOLE controls file regardless, so
    # filtering can never smuggle an invalid child past a refusal.
    only = [a for a in sys.argv[1:] if not a.startswith("-")]
    selected = [
        c for c in controls["children"]
        if not only or c["series"] in only or c["child_id"] in only
    ]
    if only and not selected:
        raise ValueError(
            f"filter {only} matched no child; series are "
            f"{sorted(series_spec)}"
        )
    if only:
        print(f"FILTERED RUN: {len(selected)} of {len(controls['children'])} "
              f"children, matching {only}")
    y_wide_launch_refusal(controls, _wide_prices, selected, only)      # S33: the 8 GiB cap on this launch set, before anything is written

    RUNS.mkdir()
    matrix = []
    for child in selected:
        child_id = child["child_id"]
        series = series_spec[child["series"]]
        if child.get("mm_role") == "steady":    # MM_STEADY: a stock-solver case, built whole by y_mm_build_steady
            matrix.append(y_mm_build_steady(child, series, series["y_gate"], series["y_gate"]["mesh"]["counts"]["nCells"]))
            continue
        if "ax_role" in child:                  # AX_STEADY: a stock-solver case, built whole by ax_build_steady; a clot role is refused (release 2's builder does not exist)
            if child["ax_role"] != "steady":
                raise ValueError(f"{child_id}: ax_role {child['ax_role']!r} has no builder in this release (AX_ROLES_ADMITTED = {AX_ROLES_ADMITTED})")
            matrix.append(ax_build_steady(child, series))
            continue

        # PER-SERIES GEOMETRY. Everything without an override gets the mural
        # gate's geometry byte for byte, so no existing child moves. The
        # cohesive-tear series needs its own because a smaller clot needs a
        # smaller epsilonC needs a finer mesh -- see the override's own _why.
        g = dict(gate_geometry)
        clot = dict(gate_clot)
        g.update({k: v for k, v in series.get("geometry_override", {}).items()
                  if not k.startswith("_")})
        clot.update({k: v for k, v in series.get("clot_override", {}).items()
                     if not k.startswith("_")})
        # CHILD-LEVEL OVERRIDES, added for the throat-occlusion study, where
        # the whole point is that children differ in clot radius and clot
        # POSITION while sharing one geometry. Applied after the series ones
        # so a child wins, and "_"-prefixed keys stay commentary as everywhere
        # else. Every existing child omits both keys and is untouched.
        g.update({k: v for k, v in child.get("geometry_override", {}).items()
                  if not k.startswith("_")})
        clot.update({k: v for k, v in child.get("clot_override", {}).items()
                     if not k.startswith("_")})
        ext = series.get("y_gate")          # the Y series' external mesh and gate (None for every other series)
        cells = g["nx"] * g["ny"] * g["nz"] if ext is None else ext["mesh"]["counts"]["nCells"]
        if cells != g["expected_cell_count"]:
            raise ValueError(
                f"{child_id}: geometry declares {g['expected_cell_count']} "
                f"cells but the mesh has {cells}"
            )
        # The interface must stay resolved. Four cells is what every case in
        # this project has used; three is where the tanh starts to wobble and
        # |grad c| stops being a reliable interface locator.
        # THE SHELL ANNULUS MUST CONTAIN BULK MATERIAL, checked HERE rather
        # than discovered in Colab.
        #
        # Run 20260817-210800 lost both semisphere-dome children to the initialiser's
        # own guard -- "max chi over shell cells is 0.902, below 0.95" -- after
        # blockMesh had already run, in a session that had to be paid for. The
        # condition is arithmetic on numbers this file already holds, so there
        # is no reason it could not have been refused before the package was
        # ever built.
        #
        # A core/shell clot has a shell of thickness R - core_radius. If that
        # is thinner than about 3 interface widths the annulus lies inside the
        # clot/blood interface, never reaches chi = 1, and the core's modulus
        # and permeability get applied to material that is not solid.
        #
        # On the 8.5 um dome at epsilonC = 3 um, 3*epsilonC = 9 um EXCEEDS
        # THE WHOLE RADIUS, so no core radius satisfies it -- not even zero.
        # Resolving a core there needs epsilonC <= 2 um and h <= 0.5 um, i.e.
        # 300x90 cells and a smaller dt: about 3.4x the work. That is why the
        # stage-3 semisphere children waive the core instead.
        if series.get("core_shell") and clot.get("shape") == "semisphere":
            # A SEATED core is 0.5R off the clot's centre, so its clearance is
            # R - sqrt(r^2 + 0.25 R^2), NOT R - r. Using the concentric formula
            # on a seated core overstates the shell by several microns and
            # would wave through exactly the configuration the initialiser then
            # refuses in a paid Colab session. See initialise_cases.py.
            if clot.get("core_seated"):
                shell_thickness = clot["radius_m"] - math.hypot(
                    clot.get("core_radius_m", 0.0), 0.5 * clot["radius_m"]
                )
            else:
                shell_thickness = (
                    clot["radius_m"] - clot.get("core_radius_m", 0.0)
                )
            widths = shell_thickness / g["interface_width_m"]
            if widths < 3.0:
                raise ValueError(
                    f"{child_id}: the shell annulus is {shell_thickness:.3g} m "
                    f"= {widths:.2f} interface widths, below the 3.0 the "
                    f"initialiser requires (it checks max chi over shell cells "
                    f">= 0.95). radius {clot['radius_m']:.3g} m, core "
                    f"{clot.get('core_radius_m', 0.0):.3g} m, epsilonC "
                    f"{g['interface_width_m']:.3g} m. Note 3*epsilonC = "
                    f"{3 * g['interface_width_m']:.3g} m: if that exceeds the "
                    f"radius, NO core works and the core must be waived or "
                    f"epsilonC reduced with h refined to match."
                )

        # THE XU DOME (design 2026-09-29-case-xu2017-fig5, section 1): its
        # floors -- lumen gap, buried core, attachment -- refused here on the
        # shape the initialiser draws. Recorded in child.json below.
        dome_margins = None
        disc_margins = None
        if clot.get("shape") == "halfEllipseDome":
            dome_margins = dome_floors(child_id, g, clot)

        cells_across = g["interface_width_m"] / g["h_m"]
        eps_floor = interface_cells_floor(child["series"], series)      # 4.0; 2.0 on y_mca_2h only (DECISIONS D1 of docket 20261211-1750)
        if cells_across < eps_floor - 1e-9:
            raise ValueError(
                f"{child_id}: epsilonC = {g['interface_width_m']} on h = "
                f"{g['h_m']} is {cells_across:.2f} cells across the interface; "
                f"{'four' if eps_floor == 4.0 else eps_floor} is the floor this project has held to"
            )
        # THE OCCLUSIVE PLUG (design 2026-10-14-case-symmetric-y-plug.md rev. 2.1 section 4): a clot shape drawn by scripts/y_gate/y_plug.py on the Y mesh. It is EXEMPT from the
        # 3 eps lumen-gap floor every other shape holds, at both walls: the plug OVERLAPS the lateral walls (Wp 1.70 D0 against the parent's 1 D0, so the seal row is bulk clot) and
        # its front sits 0.10 D0 (0.97 eps) upstream of the apex by design (the approach the verdict measures). It exists ONLY on a Y plug series.
        import y_plug      # scripts/y_gate/y_plug.py (stdlib only; the Y path's own module)
        plug_block = None
        if clot.get("shape") == "occlusive plug":
            plug_block = y_plug_floors(child_id, g, clot, ext, series)
        elif ext is not None and y_series_kind(ext) == "plug":
            raise ValueError(f"{child_id}: a child of the plug series {child['series']} must carry the 'occlusive plug' clot (got {clot.get('shape')!r})")
        # THE WIDE STADIUM (BATCH 86): the 2 D0 clot of the wide series, drawn by y_initialise.py; its floors (the closer contour gap, the ROW RULE: >= 3 rows with q > 0.5 to each wall, MEASURED on the
        # generated q) are refused here, on the replica's cell centres. A child of the wide series carries it, or {"shape": "none"} (the clot-free gate child); any other series refuses it (y_wide_floors).
        elif clot.get("shape") == y_plug.STADIUM_SHAPE or (ext is not None and y_series_kind(ext) == "wide" and clot.get("shape") != "none"):
            if clot.get("shape") != y_plug.STADIUM_SHAPE:
                raise ValueError(f"{child_id}: a child of the wide series {child['series']} must carry the 'stadium' clot or the clot-free 'none' (got {clot.get('shape')!r})")
            plug_block = y_wide_floors(child_id, g, clot, ext, series, child)
        if ext is None and not math.isclose(g["h_m"], g["channel_height_m"] / g["ny"],
                                            rel_tol=1e-9):
            raise ValueError(f"{child_id}: h_m disagrees with channel_height/ny")
        if ext is None and not math.isclose(g["h_m"], g["channel_length_m"] / g["nx"],
                                            rel_tol=1e-9):
            raise ValueError(f"{child_id}: h_m disagrees with channel_length/nx")

        # A THROAT CHILD KEEPS BOTH INVARIANTS ABOVE. The mesh blockMesh
        # builds is the ordinary uniform block; apply_throat.py bends it
        # afterwards by scaling y, which changes no cell count and no
        # streamwise spacing. What it does change is the throat's dy, and
        # that is what sets dt -- maxDeltaT() uses the CUBE ROOT OF THE
        # MINIMUM CELL VOLUME, so a 20 um throat at ny = 70 takes dt from
        # 2.045e-06 to 1.508e-06 s. Checked, not assumed: it is the whole
        # cost argument for this study.
        if g.get("throat_height_m") is not None:
            for key in ("taper_start_x_m", "taper_length_m", "throat_height_m"):
                if g.get(key) is None:
                    raise ValueError(
                        f"{child_id}: a throat child needs {key}"
                    )
            hth = g["throat_height_m"]
            if not 0.0 < hth < g["channel_height_m"]:
                raise ValueError(
                    f"{child_id}: throat_height_m {hth} must lie strictly "
                    f"between 0 and the channel height {g['channel_height_m']}"
                )
            x1 = g["taper_start_x_m"]
            x2 = x1 + g["taper_length_m"]
            if x2 > g["channel_length_m"]:
                raise ValueError(
                    f"{child_id}: the taper ends at {x2} m, past the end of "
                    f"the {g['channel_length_m']} m channel"
                )
            # THE CLOT'S STREAMWISE EXTENT, for either shape. A semisphere is
            # bounded by its radius; a cap by half its injury length. Reading
            # radius_m unconditionally would raise KeyError on a cap child
            # rather than checking it, which is the wrong kind of failure for
            # a geometry guard.
            if clot.get("shape") in ("semisphere", "disc"):
                half_extent = clot["radius_m"]
            else:
                half_extent = 0.5 * g["injury_length_m"]
            # A DISC'S CENTRE IS ITS OWN KEY (centre_x_m), not
            # injury_centre_x_m -- the free-shell series places it by the
            # case design (P1), not by the injury band every other throat
            # shape reuses. Falling back to injury_centre_x_m here would
            # silently check the wrong window against the taper.
            clot_centre_x = (
                clot["centre_x_m"] if clot.get("shape") == "disc"
                else g["injury_centre_x_m"]
            )
            clot_x_min = clot_centre_x - half_extent
            clot_x_max = clot_centre_x + half_extent

            if clot.get("shape") == "disc":
                # A FREE DISC PLACED IN THE TAPER (design
                # 2026-10-02-case-free-shell-throat, rev. 3, S2-S3): neither
                # of the two placements below applies. The lodged placement
                # (clot_in_throat) demands the clot sit entirely past x2; the
                # "clear of the narrowing" placement below demands it sit
                # entirely before x1. This design deliberately places the
                # disc AT x = 154.9 um, inside the 120-220 um taper, close to
                # the opening (Alireza, DECISIONS 2026-10-02). The floor that
                # applies is the TRUE distance to the CURVED top wall at
                # every x the disc spans (apply_throat.channel_height, the
                # same formula the mesh is bent with), not the flat
                # channel_height_m the other two placements assume.
                if clot_x_min < 0.0 or clot_x_max > g["channel_length_m"]:
                    raise ValueError(
                        f"{child_id}: the disc spans x = {clot_x_min:.3g}-"
                        f"{clot_x_max:.3g} m, outside the "
                        f"{g['channel_length_m']:.3g} m channel"
                    )
                disc_cx = clot["centre_x_m"]
                disc_cy = clot["centre_y_m"]
                disc_r = clot["radius_m"]
                epsilon = g["interface_width_m"]
                # THE TRUE (EUCLIDEAN) MINIMUM DISTANCE from the disc's
                # centre to the SAMPLED top-wall curve, over the WHOLE curve
                # -- not the vertical distance directly above the centre,
                # which is wrong wherever the wall slopes (`ce-placement-
                # 250.py`'s top_gap, reproduced term for term so the floor
                # checked here is the floor the placement was chosen
                # against). h_m-scale sampling (0.1 um step here, matching
                # the probe) resolves the 0.286 um throat cell comfortably.
                n_samples = 3201
                step = g["channel_length_m"] / (n_samples - 1)
                nearest = min(
                    math.hypot(i * step - disc_cx,
                               apply_throat.channel_height(
                                   i * step, g["channel_height_m"], hth, x1, x2
                               ) - disc_cy)
                    for i in range(n_samples)
                )
                top_gap = nearest - disc_r
                widths = top_gap / epsilon
                if widths < 3.0:
                    raise ValueError(
                        f"{child_id}: the disc's narrowest true gap to the "
                        f"top wall is {top_gap:.3g} m = {widths:.2f} "
                        f"interface widths, below the 3.0 floor (epsilonC "
                        f"{epsilon:.3g} m)"
                    )
                # THE BOTTOM GAP. Zero is allowed ONLY under a declared
                # rests_on_wall ("rests_on_wall true allows a zero bottom gap
                # and only that", design S2); any other bottom clearance
                # holds the same 3*epsilon floor as the top.
                bottom_gap = disc_cy - disc_r
                if clot.get("rests_on_wall"):
                    if not math.isclose(bottom_gap, 0.0, abs_tol=1e-9):
                        raise ValueError(
                            f"{child_id}: rests_on_wall is declared but the "
                            f"disc's bottom gap is {bottom_gap:.3g} m, not "
                            f"zero; centre_y_m must equal radius_m exactly "
                            f"for a wall-resting disc"
                        )
                elif bottom_gap / epsilon < 3.0:
                    raise ValueError(
                        f"{child_id}: the disc's bottom gap is "
                        f"{bottom_gap:.3g} m = {bottom_gap / epsilon:.2f} "
                        f"interface widths, below the 3.0 floor, and "
                        f"rests_on_wall is not declared"
                    )
            else:
                # The clot must start in the FULL-HEIGHT section. If the taper
                # began under the clot, the initialised clot would be cut by
                # the sloping wall and its blockage at t=0 would not be the
                # value every calibrated number was derived for.
                if clot_x_max >= x1:
                    raise ValueError(
                        f"{child_id}: the clot reaches x = {clot_x_max:.3g} m "
                        f"but the taper starts at {x1:.3g} m; the clot must "
                        f"be clear of the narrowing at t = 0"
                    )
            # THE SKEW THIS COSTS. Scaling y tilts the top of each cell by
            # dH/dx*h against a cell height of H/ny; the cosine puts its
            # steepest slope at the taper midpoint. The case ships
            # nNonOrthogonalCorrectors 0, which is right for the orthogonal
            # Cartesian mesh every other child runs on and NOT right here, so
            # throat children raise it -- see the fvSolution edit below.
            slope_max = (
                (g["channel_height_m"] - hth) * math.pi
                / (2.0 * g["taper_length_m"])
            )
            dy_mid = 0.5 * (g["channel_height_m"] + hth) / g["ny"]
            skew_deg = math.degrees(math.atan(slope_max * g["h_m"] / dy_mid))
            if skew_deg > 45.0:
                raise ValueError(
                    f"{child_id}: the taper skews cells by {skew_deg:.1f} deg "
                    f"(max wall slope {math.degrees(math.atan(slope_max)):.1f} "
                    f"deg). Lengthen taper_length_m: skew falls as 1/L."
                )

        elif clot.get("shape") == "disc":
            # A FREE DISC IN A STRAIGHT CHANNEL (S25 B76-5a): there is no taper, so none of the throat branch's
            # placement floors ran. The same 3 interface widths of lumen the throat branch holds are checked here,
            # on the true gaps of a flat channel: below, above, and the disc inside the channel's length.
            _eps = g["interface_width_m"]
            _cx, _cy, _r = clot["centre_x_m"], clot["centre_y_m"], clot["radius_m"]
            if _cx - _r < 0.0 or _cx + _r > g["channel_length_m"]:
                raise ValueError(f"{child_id}: the disc spans x = {_cx - _r:.3g}-{_cx + _r:.3g} m, outside the "
                                 f"{g['channel_length_m']:.3g} m channel")
            _bot = _cy - _r
            _top = g["channel_height_m"] - _cy - _r
            if clot.get("rests_on_wall"):
                if not math.isclose(_bot, 0.0, abs_tol=1e-9):
                    raise ValueError(f"{child_id}: rests_on_wall is declared but the disc's bottom gap is {_bot:.3g} m, "
                                     f"not zero")
            elif _bot / _eps < 3.0:
                raise ValueError(f"{child_id}: the disc's bottom gap is {_bot:.3g} m = {_bot / _eps:.2f} interface "
                                 f"widths, below the 3.0 floor, and rests_on_wall is not declared")
            if _top / _eps < 3.0:
                raise ValueError(f"{child_id}: the lumen above the disc is {_top:.3g} m = {_top / _eps:.2f} interface "
                                 f"widths, below the 3.0 floor")
            disc_margins = {"bottom_gap_m": _bot, "bottom_gap_interface_widths": _bot / _eps,
                            "top_gap_m": _top, "top_gap_interface_widths": _top / _eps}

        if ext is not None:
            # The Y mesh has no channel height: the parent mean is the gate-5 drive (0.94 cm/s centreline / 1.5, in sim units) and the
            # wall shear rate is the planar Poiseuille value in the parent, BOOKKEEPING (child.json); nothing reads either as an input.
            u_mean = y_drive(ext)["u_mean_sim_m_s"]
            gamma = 6.0 * u_mean / ext["geometry_sim"]["widths_m"][0]
        else:
            gamma = child["wall_shear_rate_1_s"]
            u_mean = gamma * g["channel_height_m"] / 6.0
        if ext is None:
            override = series.get("geometry_override", {})
            # A SERIES WITH ITS OWN FLOW AXIS (the Xu series, 2026-09-30): each
            # child declares its OWN inlet velocity, and both the rate and the
            # velocity must sit on the series' axis. Numerics 02 Q4's trap: one
            # series-level velocity would run all four Xu children at the 1000
            # 1/s inlet. The check moves to the series' axis; it does not weaken
            # -- the geometry check below still binds U = gammaDot H / 6.
            series_axis = series.get("flow_axis")
            if series_axis:
                table = dict(zip(series_axis["wall_shear_rate_1_s"],
                                 series_axis["mean_velocity_m_s"]))
                if len(table) != len(series_axis["wall_shear_rate_1_s"]) or len(
                        series_axis["wall_shear_rate_1_s"]) != len(
                        series_axis["mean_velocity_m_s"]):
                    raise ValueError(
                        f"{child_id}: series '{child['series']}' flow_axis must "
                        f"pair each shear rate with one velocity")
                if gamma not in table:
                    raise ValueError(
                        f"{child_id}: wall shear rate {gamma} 1/s is not on series "
                        f"'{child['series']}''s flow_axis "
                        f"{series_axis['wall_shear_rate_1_s']}; declare it or fix "
                        f"the typo")
                if "mean_velocity_m_s" in override:
                    raise ValueError(
                        f"{child_id}: series '{child['series']}' declares a "
                        f"flow_axis AND a series-level mean_velocity_m_s; one "
                        f"inlet velocity for every child is the trap the axis "
                        f"exists to close")
                if "mean_velocity_m_s" not in child:
                    raise ValueError(
                        f"{child_id}: series '{child['series']}' declares its own "
                        f"flow_axis, so each child must declare its "
                        f"mean_velocity_m_s; a missing one must not fall back to "
                        f"any other child's inlet")
                if not math.isclose(child["mean_velocity_m_s"], table[gamma],
                                    rel_tol=1e-9):
                    raise ValueError(
                        f"{child_id}: mean_velocity_m_s "
                        f"{child['mean_velocity_m_s']} is not the flow_axis value "
                        f"{table[gamma]} for gammaDot {gamma}")
                expected = child["mean_velocity_m_s"]
            else:
                # Both axes are consulted: the venous flow_axis and the arterial
                # deformation_axis. A shear rate on NEITHER is a typo, not a new
                # operating point, and must not be silently accepted.
                declared = {}
                for axis in ("flow_axis", "deformation_axis"):
                    a = controls[axis]
                    declared.update(
                        dict(zip(a["wall_shear_rate_1_s"], a["mean_velocity_m_s"]))
                    )
                if gamma not in declared:
                    raise ValueError(
                        f"{child_id}: wall shear rate {gamma} 1/s is on neither "
                        f"flow_axis nor deformation_axis; declare it or fix the typo"
                    )
                expected = declared[gamma]
            # A SERIES WITH ITS OWN CHANNEL HEIGHT HAS ITS OWN U_mean. flow_axis
            # tabulates U against a 60 um channel; the cohesive-tear series runs a
            # 45 um one, so comparing against the tabulated value would refuse a
            # correct case. It must declare the velocity its own geometry implies,
            # and that declaration is then checked against the geometry exactly as
            # before -- the check moves, it does not weaken.
            if "channel_height_m" in override and not series_axis:
                if "mean_velocity_m_s" not in override:
                    raise ValueError(
                        f"{child_id}: series '{child['series']}' overrides "
                        f"channel_height_m but does not declare mean_velocity_m_s. "
                        f"Falling back to the flow_axis value would silently score "
                        f"this child against a channel height it does not have."
                    )
                expected = override["mean_velocity_m_s"]
            if not math.isclose(u_mean, expected, rel_tol=1e-9):
                raise ValueError(
                    f"{child_id}: U_mean {u_mean} does not match the declared "
                    f"{expected} for gammaDot {gamma}"
                )

        case = RUNS / child_id
        shutil.copytree(TEMPLATE, case)
        # A THROAT CHILD USES THE SAME SINGLE-BLOCK MESH AS EVERY OTHER ONE.
        # The narrowing is applied AFTER blockMesh by apply_throat.py, which
        # scales each point in y by H(x)/H. That keeps the topology identical
        # -- no extra blocks, no shared faces, no divisions to disagree -- and
        # it is the only way to get a wall with ZERO slope at both joins.
        # A multi-block taper was built first and discarded: it put a slope
        # discontinuity at each join, which is a salient corner in the one
        # place the measurement is taken.
        if ext is not None:
            y_gate_install_mesh(case, ext if plug_block is None else dict(ext, plug=plug_block))
        else:
            (case / "system" / "blockMeshDict").write_text(mural_gen.planar_mesh(g))
        mm_fan = None                            # Y_MM: (P, R) of the resistive inlet, derived from the series block (y_mm_units); None for every other series
        if child["series"] in Y_MM_SERIES:
            _dm = y_mm_child_drive(child, series, y_mm_derived(series))      # BATCH 111: a child that names a drive_override has its own P and R (y_mm_drive_refusal admitted it)
            mm_fan = (_dm["P_m2_s2"], _dm["R_fan"])
            if RESISTANCE_ARM_KEY in child:      # BATCH 113 bc_change: the inlet fanCurve R is the arm's (bc_change_refusal admitted the arm against the source's R_in); the outlet is the arm's coded entry
                mm_fan = (_dm["P_m2_s2"], float(child[RESISTANCE_ARM_KEY]["inlet_R"]))
        _configure_fields = mural_gen.configure_fields if ext is None else y_gate_configure_fields
        _configure_fields(case, u_mean, {
            # Requirement of 2026-09-01. A fixed inlet velocity pins the flow rate, so
            # an occluding throat cannot show a velocity drop -- the solver
            # raises pressure instead. Only children that ask for it switch;
            # every existing child leaves these keys unset and keeps the
            # velocity inlet it was validated with.
            "pressure_driven": bool(series.get("pressure_driven")),
            "mm_fan": mm_fan,
            "resistance_arm": child.get(RESISTANCE_ARM_KEY),      # BATCH 113: read only by y_gate_configure_fields (the p outlet entry) and y_gate_readback_fields
            # BATCH 86: the wide series' U is zeroGradient at the outlets too (read only by y_gate_configure_fields; Y_WIDE_BCS).
            "outlet_u_zero_gradient": ext is not None and y_series_kind(ext) == "wide",
            "inlet_pressure_m2_s2": child.get(
                "inlet_pressure_m2_s2",
                series.get("inlet_pressure_m2_s2", 0.0),
            ),
            "wall_condition": series["wall_condition"],
            "adhesive_strength_pa": child["adhesive_strength_pa"],
            # Selects which stress the bond reads. See us_bottom_entry():
            # sigmaD is only written by solveSkeleton(), which the Eulerian
            # path never calls, so an Eulerian child pointed at it has an
            # inert failure criterion.
            "eulerian_solid": bool(True),
            # Whether the clot was carried by its own skeleton velocity or by
            # the fluid. It changes what the phase field MEANS, so it is
            # recorded next to the result rather than left in the case files.
            "two_velocity_skeleton": True,
            # FREE WALLS (design 2026-10-02-case-free-shell-throat, rev. 3,
            # S5/S7.3). Series-level only, so every existing child -- which
            # omits both -- keeps the implicit-latch bottom entry and the
            # fixedValue top entry it was validated with.
            "wall_bond_free": bool(series.get("wall_bond_free")),
            "top_wall_adhesion": bool(series.get("top_wall_adhesion")),
        })

        # THE GENERATED 0/Us IS RE-READ AND CHECKED, not trusted, because
        # this is the one dictionary red team 03/04 found silently wrong
        # twice (F1, F2, 04 #1). Refuses a free-shell child whose 0/Us lacks
        # ANY of adhesiveStrength/sigma/q/injury/bonded on EITHER wall
        # (design S3b/S7.3). Gated on wall_bond_free so no existing child's
        # build is touched.
        if series.get("wall_bond_free") and ext is None:
            us_text = (case / "0" / "Us").read_text()
            m_bottom = re.search(r"(?s)bottom\s*\{(.*?)\}", us_text)
            m_top = re.search(r"(?s)top\s*\{(.*?)\}", us_text)
            if not m_bottom or not m_top:
                raise ValueError(
                    f"{child_id}: 0/Us has no readable bottom/top patch block"
                )
            for label, body in (("bottom", m_bottom.group(1)),
                                 ("top", m_top.group(1))):
                for key in ("adhesiveStrength", "sigma", "q", "injury",
                            "bonded"):
                    if not re.search(rf"\b{key}\b", body):
                        raise ValueError(
                            f"{child_id}: 0/Us {label} patch is missing "
                            f"'{key}'; a free-shell wall must declare "
                            f"adhesiveStrength, sigma, q, injury and bonded "
                            f"explicitly or the bond is not provably off "
                            f"(design S3/S3b)"
                        )
                if not re.search(r"injury\s+uniform\s+0\b", body):
                    raise ValueError(
                        f"{child_id}: 0/Us {label} patch's injury is not "
                        f"'uniform 0'; a non-empty injury band would latch a "
                        f"bond this series exists to avoid"
                    )
                if not re.search(r"bonded\s+uniform\s+0\b", body):
                    raise ValueError(
                        f"{child_id}: 0/Us {label} patch's bonded is not "
                        f"'uniform 0'"
                    )

        # Read BEFORE the properties block, because the FSI entries written
        # there depend on it. It used to be defined a hundred lines below its
        # first use, which is a NameError waiting for the first child that
        # sets it.
        eulerian_solid = bool(True)

        # READ AND CHECKED HERE, OUTSIDE the `if eulerian_solid:` block below.
        # This guard first went inside it, where it was unreachable in exactly
        # the case it exists to reject: with eulerian_solid False the whole
        # block is skipped and the guard could never fire. dry_run.py caught
        # it -- "the generator ACCEPTED two_velocity_skeleton without
        # eulerian_solid" -- which is the entire reason the negative test was
        # written before the guard was trusted. A check that cannot fail has
        # not passed.
        two_velocity = bool(True)

        props = case / "constant" / "phaseClotProperties"
        growing = bool(series["growth"])

        # GROWTH RATE MULTIPLIER. alpha ONLY, and it defaults to 1 so every
        # existing child keeps the calibrated value byte for byte.
        #
        # Growth is a 100 s process and the tear a 0.01 s one. There is no
        # window in which both are visible at their true rates, and running
        # the tear at the growth timestep is 800000 steps. Scaling alpha is a
        # declared time rescaling of the deposition-to-interface-speed
        # conversion; the platelet kinetics (k0, D) are untouched, so growth
        # stays transport-limited and simply runs faster. The realised Vn and
        # clotVolume are logged every step, so the factor is auditable.
        growth_multiplier = float(child.get("growth_rate_multiplier", 1.0))
        if growth_multiplier != 1.0 and not growing:
            raise ValueError(
                f"{child_id}: growth_rate_multiplier "
                f"{growth_multiplier} is set on a child whose series has "
                f"growth off; it would do nothing and read as though it had"
            )
        alpha_used = growth["alpha_m2_s"] * growth_multiplier if growing else 0.0

        # MECHANICS OFF IS A REAL CONFIGURATION, NOT A DEGRADED ONE, and the
        # throat-occlusion study needs it. With clotMechanics off the solver
        # takes the v2 rigid path, whose momentum equation carries
        # fvm::Sp(lambda_, U_) -- the Angot/Bruneau/Fabrie penalisation that
        # makes the clot a STATIONARY OBSTACLE. That is exactly what a static
        # occlusion curve wants, and it is also what makes it cheap: no Us, no
        # be, and dt bounded by the fluid Courant alone rather than by the
        # elastic one.
        #
        # It matters that this is the `else` branch. Run 20260823-102340
        # established that lambda_ is a nonzero FIELD on the Eulerian path
        # while being absent from the equation there -- so a child that wanted
        # a rigid obstruction and left mechanics ON would get no obstruction
        # and a plausible-looking clotPenalty field to go with it.
        mechanics_on = bool(True)
        for key, value in {
            # DIFFUSION OFF, and it exists because gate_a_exact failed at
            # 3.04e-3 (run 20260822-085149) after the carrier fix took the
            # deviation from 0.0211 to 0.00304 -- a real 7x, and not the
            # machine precision that was predicted.
            #
            # The c equation carries NO diffusion when mobility = 0. The Wp
            # equation always carries fvc::laplacian(qEff*D, w), and at
            # D = 1e-10, h = 0.5 um, dt = 2.5e-6 s the Fourier number is 1e-3
            # PER STEP -- about 0.4 over the gate window, which is not a
            # rounding. Diffusion of a uniform field is exactly zero so it
            # cannot seed the deviation, but it spreads whatever seed exists
            # across the whole domain, which is why the residual shows up at
            # q >= 0.5 (pure blood, |w-1| = 3.6e-4) where no 1/q amplification
            # is available to explain it.
            #
            # This knob is a DIAGNOSTIC, not a physics choice: D = 0 removes
            # platelet diffusion entirely and is not a configuration any
            # production run may use. It exists so the question "is the
            # diffusion term carrying the residual?" is answered by measurement
            # instead of by another confident prediction.
            "D": 0.0 if child.get("diffusion_off") else growth["D_m2_s"],
            "alpha": alpha_used,
            # CLOT-SIDE DIFFUSION EXTENSION. Written per child so the platelet
            # runaway of run 20260818-232055 (w: 1 -> 6372 against a bound of
            # 1.1) can be probed without a recompile. The template value 1e-6
            # is far below the q ~ 0.02 band where that runaway actually lives,
            # so the floor never activated there; raising it is the direct test
            # of whether the concentration is what needs arresting.
            "qFloor": child.get("q_floor", 1e-6),
            # ADHESION OFF is a gate condition, not a physics choice. Gate A of
            # AM2020_platelet_content_formulation_derivation.md needs k = 0 so
            # that adhesion cannot act on w.
            #
            # THIS COMMENT USED TO CLAIM that k = 0 plus mobility = 0 makes
            # "w == 1 an exact solution and the gate a machine-precision test".
            # Run 20260822-085149 disproved it: with both off, and with the
            # carrier fix in, gate_a_exact still measured 3.04e-3. The claim
            # forgot the diffusion term, which the Wp equation carries and the
            # c equation does not. k = 0 and mobility = 0 are NECESSARY for
            # exactness; whether they are SUFFICIENT is what diffusion_off is
            # being used to find out.
            "k0": (
                0.0 if child.get("adhesion_off")
                else (growth["k0_m_s"] if growing else 0.0)
            ),
            # MOBILITY OFF makes c purely advected, so q satisfies its own
            # conservation law and w == 1 is EXACT rather than approximate.
            # With mobility on it is only approximate -- gate B, reported not
            # gated. Same derivation, section 5.
            "mobility": (
                0.0 if child.get("mobility_off")
                else growth["mobility_m4_s"]
            ),
            "epsilonC": g["interface_width_m"],
            # gradFloor MUST SCALE WITH THE INTERFACE. It regularises
            # normal_ = gradC/max(|gradC|, gradFloor), and at the shipped
            # 1e-12 it sat SEVENTEEN orders below the true interface gradient
            # 2/epsilonC = 5e5 1/m. Consequence measured in run
            # 20260819-204541: a bulk noise gradient of 4.4e-5 1/m -- in a cell
            # with c = 1.000000 and interfaceDelta ten orders below the real
            # interface -- was renormalised to a FULL UNIT NORMAL, and Vn
            # reported 1.05e-6 m/s in pure blood. The c source is masked by
            # phaseGradient so it never corrupted c, but the diagnostic and
            # gate E both read it.
            #
            # 1e-3 of the true interface gradient: the real interface
            # (|gradC| ~ 5e5) is unaffected and still yields a unit normal,
            # while bulk noise is suppressed by ~1e7. It shifts phaseGradient
            # at the interface by 0.1%, which is a real if small change to the
            # growth weight and is reported rather than buried.
            "gradFloor": 1.0e-3*2.0/g["interface_width_m"],
            "ell": g["ell_m"],
            "G": s25_g_pa(child),
            "poissonRatio": fixed["poissonRatio"],
            "k0p": child["k0p_m2"],
            "etaRes": fixed["etaRes"],
            "DgDetach": fixed["DgDetach"],
            "Gc": child.get("Gc_j_m2") or fixed["Gc_j_m2"],
            # THE PLASMA, per series (red team 05 #1): the Xu series runs
            # Xu's 4 cP (rho 1025, nu 3.9024e-6); every other series omits
            # the keys and keeps material_fixed byte for byte.
            "rho": series.get("rho_kg_m3", fixed["rho_kg_m3"]),
            "nu": series.get("nu_m2_s", fixed["nu_m2_s"]),
            "fsiRelaxation": coupling["fsiRelaxation"],
        }.items():
            replace_entry(props, key, value)
        props_write_pore_viscosity(props, series, fixed)      # S33 F4: the required `nuPore` beside nu (the template does not carry it)


        # CORE/SHELL MATERIAL. Off by default; when off the solver's blend is
        # the identity and every material field is uniform and equal to the
        # scalar it was built from.
        core_shell = bool(series.get("core_shell", False))
        # THE PHASE-FIELD CLIP -- a MEASUREMENT, default off.
        #
        # Nothing else in this solver bounds c: mobility is 0.0 in every
        # main-case child, so the double well is inert and c is a pure
        # advected scalar on `div(phiReleased,c) bounded Gauss vanLeer`,
        # a scheme that is TVD only for a divergence-free flux --  which
        # phiReleased is not. Run 20260906-004750 measured cMin = -1.619
        # with 881 of 942 offending cells having ALL FOUR neighbours also
        # below -0.9, i.e. the overshoot is interior, not interfacial.
        #
        # Turning this on clips c into [-1, 1] and REPORTS what that cost
        # (PHASE_CLOT_CLIP: clipVolumeCum, clipDVdt, clipFracOfClot). It
        # exists to decide, before any interface rewrite, whether the
        # overshoot is a saturating scheme artefact -- in which case MULES
        # is the right and sufficient repair -- or a genuinely convergent
        # advecting flux, in which case MULES would silently discard real
        # material and the pressure equation's volume source comes first.
        #
        # Left False by default so no existing child moves by one bit.
        add_or_replace_entry(
            props,
            "clipPhaseField",
            "yes" if child.get("clip_phase_field", False) else "no",
        )

        add_or_replace_entry(props, "coreShell", "yes" if core_shell else "no")
        # S15: written here, beside coreShell, and NOT inside the two-velocity
        # block -- a child that sets it anywhere gets it, and a child that
        # does not is byte-identical. Refused beforehand unless the content
        # model and a core_shell series are both present.
        for _key, _dict_key, _allowed in S15_SWITCHES:
            if _key in child:
                add_or_replace_entry(props, _dict_key, str(child[_key]))
        if core_shell:
            # Gccore is written to the SAME value as Gc on purpose. Source 33
            # has no toughness contrast -- it has no toughness -- so the blend
            # is the identity for Gc and the material difference is entirely
            # in the modulus and the permeability, which is what they measured.
            for key, value in {
                "Gcore": child["G_core_pa"],
                "Gccore": child.get("Gc_core_j_m2")
                or (child.get("Gc_j_m2") or fixed["Gc_j_m2"]),
                "k0pcore": child["k0p_core_m2"],
            }.items():
                add_or_replace_entry(props, key, value)


        # THE TWO PLATELET FORMULATIONS ARE ALTERNATIVES, never both. The
        # solver refuses the combination; this keeps the dictionaries from ever
        # expressing it. Derivation: research/designs/
        # AM2020_platelet_content_formulation_derivation.md
        #
        # DEFAULT FLIPPED TO ON, 2026-08-23, to match the solver. It was OFF,
        # and run 20260823-023233 paid for that: force_cell and force_face were
        # built by copying renorm_off, which predates this work, and both
        # silently inherited the w branch -- Wp never solved and sitting at
        # uniform 1, wMax 7312, 1446 cells out of bounds, and Vn at 0.594 and
        # 1.368 m/s contaminating the clot geometry the momentum A/B was
        # measuring.
        #
        # Wp = q*w is the conserved content; w = Wp/q divides by a quantity
        # that reaches 1.3e-5 in the clot core, a 77000x amplifier. The six
        # children that WANT the w branch pin it to false explicitly, so the
        # default no longer decides anything by accident.
        content_form = bool(True)

        # CONSTITUTIVE LAW, written for every child so it is recorded rather
        # than inherited from whatever the solver default happens to be. The
        # source-33 child asks for neoHookean because a 4 Pa shell at 1000 1/s
        # is taken well past where St Venant-Kirchhoff is valid; run
        # 20260814-224138 diverged at 72% strain doing exactly that.
        # Verified equivalent to St Venant-Kirchhoff at small strain by the
        # constitutive twins of the elastic-slab gate, run 20260815-072849:
        # both landed on max|Us| = 5.096e-12 m against a closed form.
        constitutive_model = 'neoHookean'

        # THE EULERIAN SOLID SWITCH -- stage 3 of
        # research/designs/AM2020_eulerian_solid_plan.md.
        #
        # Defaults to false, so every existing child of this case generates
        # byte for byte as before. Only the stage-3 children set it.
        #
        # Under `eulerianSolid` the skeleton displacement equation is replaced
        # by transport of the left Cauchy-Green tensor `be` on the single
        # mixture velocity. There is then no relative fluid/skeleton motion, so
        # the Brinkman drag that couples them has nothing to act on and the
        # partitioned FSI exchange has nothing to exchange. Combining it with
        # stronglyCoupledFSI would be asking for a coupling between a field and
        # itself; the solver has its own FatalError for that, and refusing here
        # names the child.
        # PICARD SWEEPS OF THE EXPLICIT STRETCH TERM, written explicitly so
        # the value a run used is in its own dictionary rather than being
        # the solver's default. Run 20260817-234636 showed three is not
        # always enough here: beSweepChange grew from 3.8e-16 to 7.9e-4
        # over the run, i.e. the iteration stopped converging as the clot
        # reached stretch 4.6. The diagnostic sweeps this.
        add_or_replace_entry(
            props, "beCorrectors", int(child.get("be_correctors", 3))
        )

        # THE ANCHOR AND THE RELEASE TEST. All four default to the
        # historical behaviour, so a child that names none of them is
        # bit-for-bit what it was before 2026-08-24. Written
        # UNCONDITIONALLY once any of them is on any child of the series,
        # so a run's own dictionary always states which anchor it had --
        # the sigmaD failure was invisible precisely because the case file
        # said nothing about it.
        add_or_replace_entry(
            props,
            "releaseSupportLimit",
            f"{float(child.get('release_support_limit', 0.0)):.12g}",
        )
        add_or_replace_entry(
            props,
            "bondHoldDilation",
            str(int(child.get("bond_hold_dilation", -1))),
        )
        add_or_replace_entry(
            props,
            "bondHoldPenalty",
            f"{float(child.get('bond_hold_penalty', 0.0)):.12g}",
        )
        # THE CORE EXEMPTION, written ONLY when the child names it, so
        # every other dictionary is byte-identical and keeps the solver
        # default (true, .C L724-726). The Xu series turns it off
        # (Alireza, 2026-09-29: nothing about the core is enforced).
        # Refused beforehand where it would be inert
        # (release_core_exempt_refusal).
        if "release_core_exempt" in child:
            add_or_replace_entry(
                props,
                "releaseCoreExempt",
                "yes" if child["release_core_exempt"] else "no",
            )

        # THE BRINKMAN DRAG, GATED ON RELEASE. Off by default, so every
        # child that predates it assembles the same matrix and no passed
        # gate moves. See research/designs/
        # AM2020_stage1_brinkman_implementation_plan.md.
        #
        # REFUSED HERE AS WELL AS IN THE SOLVER, and deliberately twice.
        # The solver's FatalError costs a VM boot and an OpenFOAM restore
        # to discover; this one costs nothing and names the child. Without
        # advect_released the release mask is identically zero, the drag
        # acts on detached material too, and the run would answer a
        # question about a model that pins emboli in the lab frame.
        brinkman = bool(True)


        # THE SKELETON VOLUME FRACTION, and it is the largest
        # uncertainty in the two-velocity formulation.
        #
        # chi = 1 - q is an INDICATOR, not a volume fraction: measured
        # on run 20260904-214345, the median clot cell has q = 0.0066
        # and 71.7% of clot cells have q < 0.05. Using chi as phi_s
        # would leave phi_f ~ 0.007 -- blood essentially absent from
        # the clot -- which contradicts the permeability model that
        # lets blood seep through it.
        #
        # 0.01 is anchored, not guessed: He, Kim & Ku (source 23)
        # report Wufsus et al. (2013) measuring a 1% platelet volume
        # fraction at k = 1.1e-2 um2 = 1.1e-14 m2, and k0pcore here is
        # 1e-14 m2. Written per child so a sweep over it is a
        # dictionary change, not a code change.
        add_or_replace_entry(
            props,
            "skeletonVolumeFraction",
            repr(float(child.get("skeleton_volume_fraction", 0.01))),
        )
        # Vanishing-phase regularisation for the skeleton row of the
        # 2x2 block. OpenFOAM calls it residualAlpha; Du & Fogelson
        # describe the same fix as "temporarily increasing theta_b by a
        # small positive constant".
        add_or_replace_entry(
            props,
            "residualPhiS",
            repr(float(child.get("residual_phi_s", 1e-4))),
        )
        # ANCHOR-INVARIANT SUPPORT for that regularisation. 0 = off,
        # and off is byte-for-byte the previous behaviour.
        #
        # residualPhiS is an ABSOLUTE threshold on phi_s, but
        # phi_s = chi*skeletonVolumeFraction, so the band it covers
        # shrinks as the anchor rises. Run 20260906-101812 measured
        # every one of the top 100 cells by |Vs| sitting at c > 0.99
        # with Kres = 0 -- the regularisation had switched itself off
        # in exactly the cells that were running away, because at
        # phi_s0 = 0.45 the diffuse tail of c puts phi_s at 1.7e-04,
        # above the 1e-4 threshold. At phi_s0 = 0.10 the same tail
        # gives 3.8e-05 and Kres still fires.
        #
        # residual_chi measures the same ramp on chi instead, rescaled
        # so the PEAK is still residualPhiS/deltaT. Region changes,
        # strength does not.
        add_or_replace_entry(
            props,
            "residualChi",
            repr(float(child.get("residual_chi", 0.0))),
        )
        # THE DILUTE DRAG FLOOR, K >= k1*chi, in 1/s. Zero = off, and
        # off reproduces every earlier child bit-for-bit.
        #
        # Kozeny-Carman is a PACKED-BED correlation and this solver
        # evaluates it two decades below its range. Measured on run
        # 20260907-111028, binning by chi: |Vs|/max|U| is 1.00 where
        # compliance (elastic weight / total drag rate) is at or below
        # ~1e-05 and 3.4-3.9 in chi = 0.005-0.1 where it reaches
        # 3.0e-04. The floor pins compliance at exactly 1/k1 wherever
        # it binds, so the peak cannot re-form somewhere else -- which
        # widening residualChi (factor 2.2, measured) cannot do.
        # Full table and the rejected alternatives are on
        # skeletonDiluteDragRate_ in the solver header.
        # SURFACE EROSION -- the only route by which this clot can
        # let go. Bulk fracture is physically unreachable here
        # (Gc/G = 1.39 m against a 40 um clot; Dg reached 6.4e-06 of
        # 1.0 after 7.9 ms on run 20260908-010836), wall peel arrests
        # once the remaining bonds unload (utilisation 0.985 -> 0.389),
        # and the release criterion is a connectivity flood fill that
        # cannot sever a connected tail. So the clot stretches without
        # bound. Threshold sourced to 1.75-3.0 Pa: Xu (33) balance the
        # accumulation and detachment coefficients at 500 1/s = 1.75 Pa
        # and Wu (15) give tau_emb = 30 dyn/cm2 = 3.0 Pa = 865 1/s.
        # THIS CASE RUNS AT 1000 1/s. The RATE is unsourced and swept,
        # exactly as adhesiveStrength is. Zero = off and reproduces
        # every earlier child byte for byte.
        add_or_replace_entry(
            props,
            "clotErosionRate",
            repr(float(child.get("clot_erosion_rate", 0.0))),
        )
        add_or_replace_entry(
            props,
            "clotErosionTauPa",
            repr(float(child.get("clot_erosion_tau_pa", 3.0))),
        )
        add_or_replace_entry(
            props,
            "skeletonDiluteDragRate",
            repr(float(child.get("skeleton_dilute_drag_rate", 0.0))),
        )
        # WHICH OPERATOR solveContentComponents() ASSEMBLES.
        #
        # `content` is the shipped Stage 1 model: upwind, no sources.
        # `matched` is the T2a identity test: the captured
        # phaseWeights_ plus the mapped source
        # theta_ref*(-0.5*laplacian(mobility,muC) + 0.5*Vn*gradPhase),
        # which makes it the exact conservative image of the legacy
        # chi equation.
        #
        # VALIDATED HERE AS WELL AS IN THE SOLVER. The solver's
        # lookupOrDefault returns "content" for a misspelling just as
        # it does for a missing key, so the solver fatals on an
        # unknown word -- but that costs a Colab boot to discover.
        # Refusing it at generation costs nothing and fails on the
        # machine that can fix it.
        content_operator = str('content')
        # ---- STAGE 2: THE ACCEPTED-TRANSFER GROWTH PATH ----
        #
        # This is the SECOND way solid enters the content, and the one
        # a search for assignments to thetaH_ cannot see: it is written
        # through an output parameter of
        # plateletContent::applyAcceptedTransfer(). The first is the
        # `matched` source above.
        #
        # THE TWO ARE MUTUALLY EXCLUSIVE and the solver refuses the
        # combination outright, because both deposit solid and the
        # inventory still balances -- each is internally paired, so
        # nothing downstream catches it. Refused here as well, for the
        # reason the contentOperator validation above gives: a Colab
        # boot is an expensive place to learn this.
        platelet_content = bool(
            True
        )
        platelet_transport_only = bool(
            child.get("platelet_transport_only", False)
        )
        # ---- STAGE 2: THE ACCEPTED-TRANSFER GROWTH PATH ----
        #
        # The SECOND way solid enters the content, and the one a
        # search for assignments to thetaH_ cannot see: it is written
        # through an output parameter of
        # plateletContent::applyAcceptedTransfer(). The first is the
        # `matched` source above, and the two are mutually exclusive.
        validate_stage2_platelet(child, content_operator)
        add_or_replace_entry(
            props,
            "plateletBindRate",
            repr(float(child.get("platelet_bind_rate", 0.0))),
        )
        add_or_replace_entry(
            props,
            "plateletDiffusivity",
            repr(float(child.get("platelet_diffusivity", 0.0))),
        )
        if "platelet_adhesion_speed" in child:
            add_or_replace_entry(
                props,
                "plateletAdhesionSpeed",
                repr(float(child["platelet_adhesion_speed"])),
            )
        # S4. DEFAULTS TO "transfer", for the same reason and by
        # the same two-place rule as phaseDeltaBasis above: the
        # solver's own fallback is "transfer" too, and this
        # generator writes the key unconditionally, so flipping
        # only the solver would have been cosmetic on this case.
        # A child that wants the Stefan front must say
        # phase_growth_driver "front" explicitly; em36 is pinned
        # to it because its JSON entry must keep describing the
        # run that exists.
        cid = child.get("child_id")
        growth_driver = str(
            'transfer'
        )
        if float(
            child.get("skeleton_volume_fraction", 0.0)
        ) <= 0:
            raise SystemExit(
                "child %s: phase_growth_driver 'transfer' "
                "divides by skeleton_volume_fraction, which "
                "is %r. The conversion is "
                "dc = -(2/theta_ref)*dtheta."
                % (cid, child.get("skeleton_volume_fraction"))
            )
        if "platelet_yield_m3" in child:
            add_or_replace_entry(
                props,
                "plateletYield",
                repr(float(child["platelet_yield_m3"])),
            )
        if platelet_transport_only:
            add_or_replace_entry(
                props, "plateletTransportOnly", "yes"
            )
        write_platelet_number_density(
            case,
            float(child["platelet_number_density_m3"]),
            float(child.get(
                "platelet_inlet_density_m3",
                child["platelet_number_density_m3"])),
            ("wall",) if ext is not None else ("bottom", "top"),
        )
        if ext is not None:
            y_gate_readback_fields(case, child_id, wide=y_series_kind(ext) == "wide", fan=mm_fan, arm=child.get(RESISTANCE_ARM_KEY))      # every written 0/ field against the patch x field table (nP is written just above)
        # nP IS SOLVED, so it needs a linear solver, and
        # solvePlateletContent calls nEqn.flux() for the boundary
        # inventory, which needs fluxRequired. Neither is in the
        # shared template -- no previous main-case child ran the
        # platelet equation. Both were missing from run
        # 20260915-062201; the restart contract fatalled first, so
        # they would have been the next two failures, one run each.
        # NO div SCHEME IS NEEDED: plateletContent::transportEqn
        # builds explicit upwind weights rather than looking one
        # up (.C:7098-7101).
        solution = case / "system" / "fvSolution"
        solution_text = solution.read_text()
        if not re.search(r"(?m)^\s*nP\s*$", solution_text):
            entry = (
                "    nP\n"
                "    {\n"
                "        solver smoothSolver;\n"
                "        smoother symGaussSeidel;\n"
                "        tolerance 1e-12;\n"
                "        relTol 0;\n"
                "    }\n"
                "    nPFinal\n"
                "    {\n"
                "        $nP;\n"
                "        relTol 0;\n"
                "    }\n"
            )
            patched, count = re.subn(
                r"(?m)^\}\n\nPIMPLE", entry + "}\n\nPIMPLE",
                solution_text, count=1)
            if count != 1:
                raise SystemExit(
                    "child %s: could not place the nP solver entry "
                    "in fvSolution -- the `}\\n\\nPIMPLE` anchor "
                    "the template has always had is gone, and a "
                    "silent skip would fatal in Colab"
                    % (child.get("child_id"),)
                )
            solution.write_text(patched)
        schemes = case / "system" / "fvSchemes"
        schemes_text = schemes.read_text()
        if "fluxRequired" not in schemes_text:
            schemes.write_text(
                schemes_text.rstrip("\n")
                + "\n\n// nEqn.flux() supplies the measured "
                  "boundary inventory flux.\nfluxRequired\n{\n"
                  "    default no;\n    nP;\n}\n"
            )
        elif not re.search(r"fluxRequired\s*\{[^}]*\bnP\s*;",
                           schemes_text, re.S):
            raise SystemExit(
                "child %s: fvSchemes already has a fluxRequired "
                "block that does not name nP; merging it blindly "
                "could drop an entry another field needs."
                % (child.get("child_id"),)
            )
        # Declared volume per bound platelet-equivalent. Inert while
        # kinetics are off -- Stage 1 multiplies nothing by it -- so
        # the placeholder cannot silently acquire authority before it
        # is sourced.
        add_or_replace_entry(
            props, "vP", repr(float(child.get("v_p_m3", 1e-17)))
        )
        # THE NETWORK PRESSURE. Run 20260905-113709 conserved the
        # clot to 2.4e-05 and then drove c to -2.74 at STEP 4: phi_s
        # nearly doubled and nothing in the model could object,
        # because elasticStress() is dev(be) only and `be` is an
        # INCOMPRESSIBLE neo-Hookean with det(be) = 1 enforced -- the
        # constitutive model had no bulk modulus anywhere.
        #
        # p_n = K_n*(phi_s - phi_s0)/(phi_s_max - phi_s), Cogan & Guy
        # Eq. 19. K_n = networkPressureCoeff * gD * G: the default of
        # 1.0 introduces NO new number, since a cross-linked gel's
        # bulk modulus is of the same order as its shear modulus and
        # reusing GField_ inherits the core/shell contrast. Anchored,
        # not fitted -- written per child so it can be swept.
        add_or_replace_entry(
            props,
            "networkPressureCoeff",
            repr(s25_network_pressure_coeff(child)),
        )
        # Close packing, where p_n diverges. 0.6 is Du & Fogelson
        # Eq. 2.25's theta_b_max, after Wufsus et al. 2013 -- the same
        # paper skeletonVolumeFraction is anchored to.
        #
        # READ THIS BEFORE REUSING 0.6: it is the anchor of their DRAG
        # coefficient xi(theta_b), not of a pressure, and Cogan & Guy
        # -- the source the pressure law is taken from -- prescribe a
        # CUBIC with a double root at phi_n = 0 rather than a pole
        # anywhere. See research/literature/AM.2020.0056-19/
        # NETWORK_COMPACTION_AUDIT.md. phiSMax is UNUSED when
        # networkPressureModel is cubic; it is still written so the
        # dictionary records what the run was configured with.
        add_or_replace_entry(
            props,
            "phiSMax",
            repr(float(child.get("phi_s_max", 0.6))),
        )
        # poleAtMax (default, the shipped law) or cubic. The pole form
        # applies a finite suction wherever there is a trace of
        # network, because p_n(0) = -K_n*phi_s0/phi_s_max is not zero;
        # run 20260905-223740 measured 88 diffuse-edge cells above
        # max|U| at phi_s0 = 0.10, one at |Vs|/|U| = 646. The cubic has
        # a double root at phi_s = 0 and the fringe term falls from
        # O(phi_s) to O(phi_s^3). Default left at poleAtMax so no
        # existing child moves.
        #
        # poleCubic, ADDED 2026-09-21, is the cubic multiplied by
        # (phiSMax - phi_s0)/(phiSMax - phi_s): the double root at
        # zero AND a pole at close packing. Both shipped laws have
        # exactly one of those and each lost a run for want of the
        # other -- poleAtMax SIGFPE at t = 9.71e-05 s
        # (20260906-210336), cubic phiSOverNominal 1.1913 and still
        # accelerating at 4e-03 s (20260921-072935) once k0p moved to
        # Xu's values and the Darcy load rose two decades. Properties
        # and pricing in scripts/check_network_pressure_law.py.
        #
        # REFUSED HERE AS WELL AS IN THE SOLVER. The solver
        # FatalErrors on an unknown name, which costs a VM boot; a
        # typo should not. The set is asserted equal to the solver's
        # by check_network_pressure_law.py so the two cannot drift.
        _npm = str('convexExcess')




        # S13 (2026-09-23): the grid-scale restoring of run
        # 20260923-135545 (research/designs/2026-09-23-S13-grid-scale-
        # restoring.md). Same contract as S10-S12.
        for _key, _dict_key, _allowed in S13_SWITCHES:
            if _key not in child:
                continue
            _val = str(child[_key])
            if _val not in _allowed:
                raise SystemExit(
                    f"create_cases.py: {child['child_id']}: {_key} "
                    f"{_val!r} is not one of {', '.join(_allowed)}."
                )
            add_or_replace_entry(props, _dict_key, _val)


        # S16 (2026-09-24): terminal rupture with a timed release,
        # the damage carried as content, the occupancy floor and the
        # tensile pressure damage (research/designs/2026-09-24-S16-
        # timed-terminal-rupture.md). Same contract as S10-S15: every
        # key is written only when the child names it (or, for the
        # terminalRelease parameters, only with the switch that reads
        # them), so every earlier child's dictionary is byte-identical.
        # Refused beforehand by s16_value_refusal and
        # s16_combination_refusal, for every child.
        _prog = bool(True)
        add_or_replace_entry(
            props, "networkCriticalStretch",
            repr(float(child.get("network_critical_stretch", 2.8))),
        )
        # S25 section 2F: S_t, then the two PHYSICAL times at S_t x their physical value (the
        # solver's timeScale x 3.3e-4 default and timeScale x 5e-4 floor are the same rule). time_scale
        # 1.0 leaves every earlier value unchanged: x * 1.0 == x.
        _time_scale = time_scale_of(child)
        add_or_replace_entry(props, "timeScale", repr(_time_scale))
        if child["series"] in Y_MM_SERIES:      # RT08 #6: k_sim is 0.06x the default floor 2.22e-16; written so the floored-cell diagnostic counts nothing (read only by this series)
            add_or_replace_entry(props, "permeabilityFloor", repr(float(series["y_mm"]["permeability_floor_m2"])))
        add_or_replace_entry(
            props, "networkReleaseTime",
            repr(float(child.get("network_release_time_s", 3.3e-4)) * _time_scale),
        )
        add_or_replace_entry(
            props, "networkDamageOnsetStretch",
            repr(float(child.get(
                "network_damage_onset_stretch", 2.105))),
        )
        add_or_replace_entry(
            props, "networkDamageStretchScale",
            repr(float(child.get(
                "network_damage_stretch_scale", 1.0))),
        )
        # S18p (2026-10-01): the log-only probe. Same contract:
        # written only when named, so every earlier dictionary is
        # identical.
        for _key, _dict_key, _allowed in S18P_SWITCHES:
            if _key not in child:
                continue
            _val = str(child[_key])
            if _val not in _allowed:
                raise SystemExit(
                    f"create_cases.py: {child['child_id']}: {_key} "
                    f"{_val!r} is not one of {', '.join(_allowed)}."
                )
            add_or_replace_entry(props, _dict_key, _val)
        # S19 (2026-10-04): the block-coupled step and R3. Same
        # contract: written only when named, so every earlier
        # dictionary is identical (an absent key is the shipped step).
        for _key, _dict_key, _allowed in S19_SWITCHES:
            if _key not in child:
                continue
            _val = str(child[_key])
            if _val not in _allowed:
                raise SystemExit(
                    f"create_cases.py: {child['child_id']}: {_key} "
                    f"{_val!r} is not one of {', '.join(_allowed)}."
                )
            add_or_replace_entry(props, _dict_key, _val)
        if "tau_v_s" in child:
            add_or_replace_entry(props, "networkViscosityTau",
                                 float(child["tau_v_s"]) * _time_scale)
        # S22 (2026-10-07): the block step's linear solver. Same contract:
        # written only when named, so every earlier dictionary is identical.
        # Validated by s22_key_refusal() (called with the series refusals).
        for _key, _dict_key in S22_KEYS:
            if _key not in child:
                continue
            _val = child[_key]
            add_or_replace_entry(
                props, _dict_key,
                ("true" if _val else "false") if isinstance(_val, bool) else _val)
        # S23 (2026-10-07): R_c, the volumetric tear ratio. Same contract: written only
        # when named (s23_key_refusal), so every earlier dictionary is identical.
        for _key, _dict_key in S23_KEYS:
            if _key in child:
                add_or_replace_entry(props, _dict_key, float(child[_key]))
        # S23 rev. 4.1: the sensitivity marker, a word. Written ONLY on the labelled child
        # (s23_build_refusal), so every other dictionary is identical.
        if "sensitivity_limit" in child:
            add_or_replace_entry(props, "sensitivityLimit", str(child["sensitivity_limit"]))


        # ON only for the demonstration series. Everywhere else the bond never
        # fails, so `released` would be identically zero -- but an fvm::div
        # with a zero flux still enters the matrix, and the growth and
        # required-strength series stay provably identical to run
        # 20260810-212211 by not having the term at all.
        # ADVECTION IS OFF FOR THE PEEL, ALWAYS. Stage 2 of Allrun turns it on.
        #
        # Run 20260811-195034 generated the demonstration children with
        # advectReleased already ON, so the moment the first faces debonded at
        # t = 0.08 the clot began advecting at the PEEL timestep: 1.216e-3 m/s
        # with dt = 0.02 and h = 1.5e-6 is an interface Courant number of 16.2,
        # 24 um of travel per step. Upwind at Co = 16 does not transport, it
        # smears: c_min went -0.997 -> -0.937 -> -0.652 -> -0.445 -> -0.145
        # between t = 0.04 and t = 0.40 while the centroid slid 120 -> 137 um.
        # The clot dissolved in place, which is precisely the outcome the
        # two-stage design was written to avoid -- and the design never
        # enforced its own precondition.
        #
        # `advecting` still records the SERIES intent, because Allrun reads it
        # from matrix.json to decide whether a child gets a transport stage at
        # all. What changes is that the dictionary the PEEL runs with says no.
        advecting = bool(True)
        for key, value in {
            # S25 section 12 item 3: the two shear rates are physical (1/s) in the controls and S_t-scaled
            # (phys/S_t) in the dictionary; s25_gamma_refusal reads the written values back.
            "gammaLow": s25_gamma_written(growth["gammaLow_1_s"], _time_scale),
            "gammaHigh": s25_gamma_written(growth["gammaHigh_1_s"], _time_scale),
            "enhancementMax": growth["enhancementMax"],
        }.items():
            add_or_replace_entry(props, key, value)
        s25_gamma_refusal(props, child["child_id"], growth, _time_scale)
        # S25 build 2: the LT keys, then read back from the written dictionary.
        s25_write_skeleton_law(props, child)
        s25_skeleton_law_readback(props, child)
        # S26 D7: the be accuracy tolerance, only for a child that names it, then read back.
        s48_write_tear_measure(props, child)
        s50_write_tear_layer(props, child)      # S50: tearLayerWidth only for a child that names tear_layer_width_m, read back
        s26_write_epsilon(props, child)
        s26_epsilon_readback(props, child)
        # BATCH 96 (probe_arm): tearIndicatorMin 0.5, only for a child that names tear_indicator_min, then read back.
        probe_arm_write_tear(props, child)
        probe_arm_tear_readback(props, child)
        # S46 Gate 3: cellSetProbeFile and its list, only for a child that names cell_set_probe_file, then read back.
        s46_write_probe(case, props, child, series)
        s46_probe_readback(case, props, child)
        # S47: the declared number of phase passes (the template's is 1), then read back.
        s47_write_passes(props, child)
        s47_passes_readback(props, child)
        s25_5a_write(case, props, child, series)
        s25_5a_readback(case, props, child, series)
        # OI-76 (S25 section 12.8): the series' plasma into physicalProperties as well, then both files read back.
        series_plasma_write(case, series)
        series_plasma_readback(case, props, child, series, fixed)
        if child["series"] in Y_MM_SERIES:
            y_mm_props_readback(props, child, series)     # timeScale, tau, release time, permeabilityFloor, G, Gc, k0p against the units derivation

        # PER-CHILD DURATION. A ladder whose rungs finish at wildly different
        # times should not all pay for the slowest: run 20260814-055141 spent
        # 8.15 hours and most of it bought nothing, because gc1em9 had
        # destroyed the clot by t = 0.02 and gc1em7 was never going to tear.
        # Falls back to the series value, so every other series is untouched.
        end_time = child.get("end_time_s", series["end_time_s"])
        write_interval = child.get(
            "write_interval_s", series["write_interval_s"]
        )

        # OUTPUT BUDGET GUARD -- refuse a child that would return a download
        # nobody can take delivery of.
        #
        # Run 20260906-210336 returned 38.89 GB because em_2vel_ps45_cub_rchi
        # finally SURVIVED: endTime 0.03 at writeInterval 2.5e-05 is 1200 time
        # directories, and a time directory of this case measures 19.5 MB
        # across its 37 fields (measured on run 20260906-004750, ASCII,
        # writePrecision 12, 31360 cells). Every child that died early hid this
        # -- Batch 20's pair wrote 2 and 5 directories -- so the cost only
        # appeared once the physics started working, which is the worst moment
        # to discover it.
        #
        # The estimate is deliberately crude: it is a per-time-directory
        # constant for THIS case's mesh and field count, and it is here to
        # catch order-of-magnitude mistakes, not to predict bytes. A child that
        # genuinely wants the full series sets accept_large_output and says why
        # in its own record.
        projected_writes = end_time / write_interval
        if child.get("write_every_step"):
            # S25 B76-RT: a full write at EVERY step up to stop_after_step (+ the overshoot a late watcher costs);
            # end_time_s is only the backstop and write_interval_s is not what writes.
            # purgeWrite keeps the last S25_RT1_PURGE_WRITE of them on disk (and so in the return).
            projected_writes = min(child["stop_after_step"] + S25_RT1_OVERSHOOT, S25_RT1_PURGE_WRITE)
        if ext is not None:
            # A Y child is priced on a Y write MEASURED at its own precision (run 20261015-233526: 22.694452 MB for a full write of the 19728-cell f = 2 mesh, 59 files incl.
            # phi, phiSkelOwn; case-engineer 41b), scaled by cell count. The 19.5 MB constant below is the channel case's (31360 cells, writePrecision 12) and priced this at 1.2
            # GB for 100 writes (x1.9 low).
            projected_gb = projected_writes * Y_PER_TIME_DIR_GB * cells / Y_PER_TIME_DIR_CELLS
            if y_series_kind(ext) == "wide":
                # BATCH 86: the wide child's writes are NOT end/write full directories: the main (full) writes, the movie and be marks on their windows, the restart sets and the log,
                # priced from sizes measured on a returned write of the same mesh (y_wide_price; the per-child and per-batch caps are y_wide_batch_refusal's).
                projected_gb = y_wide_price(child, series, cells)["bytes"] / 1e9
        else:
            projected_gb = (projected_writes * PER_TIME_DIR_GB
                            * S25_WRITE_PRECISION_BYTES_FACTOR)
        if (
            projected_gb > OUTPUT_BUDGET_GB
            and not child.get("accept_large_output", False)
        ):
            raise ValueError(
                f"{child_id}: end_time_s {end_time} / write_interval_s "
                f"{write_interval} = {projected_writes:.0f} write times, "
                f"~{projected_gb:.1f} GB returned if this child SURVIVES, "
                f"against a {OUTPUT_BUDGET_GB} GB budget. Raise "
                f"write_interval_s, shorten end_time_s, or set "
                f'"accept_large_output": true on the child and record why. '
                f"See run 20260906-210336, which returned 38.89 GB."
            )
        if end_time > series["end_time_s"] and not (child.get(RESTART_KIND_KEY) == "fixed_dt" and not is_fixed_dt_reader(child)):      # S41 Stage 0: a warm-up's end is fixed_dt_end_refusal's (src end + steps+1..2 dt)
            raise ValueError(
                f"{child_id}: end_time_s {end_time} exceeds the series "
                f"budget {series['end_time_s']}; a child may shorten its run, "
                f"not extend it past what the series costed for"
            )
        control = case / "system" / "controlDict"
        for key, value in {
            # PER CHILD, defaulting to the series value so nothing that does
            # not ask moves. The stage-3 diagnostic needs a dt control: if
            # det(be) is a temporal-resolution problem, a quarter step must
            # show it, and if it is a discretisation trace error it will not.
            "deltaT": float(child.get("delta_t_s", series["delta_t_s"])),
            "endTime": end_time,
            "writeControl": "runTime",
            "writeInterval": write_interval,
            # S25 section 2C: 17 significant digits in every generated controlDict.
            "writePrecision": S25_WRITE_PRECISION,
        }.items():
            replace_entry(control, key, value)
        restart_contract_refusal(control, child_id)

        # S16 (design section 6, em63): A WALL BUDGET. OpenFOAM 13's
        # stopAtClockTime function object (libutilityFunctionObjects) sets
        # stopAt writeNow once the solver's elapsed clock time exceeds
        # stopTime, and prints "stopAtClockTime(timeIndex=N): stopping now
        # after writing", which assess_case.py reads. runTimeModifiable is
        # false in these cases, so editing controlDict mid-run would not be
        # seen; a function object needs no re-read. Written ONLY for a child
        # that names the key, so every other controlDict is byte-identical.
        if "wall_budget_h" in child:
            ctl_text = control.read_text()
            if re.search(r"(?m)^\s*functions\b", ctl_text):
                raise SystemExit(
                    f"create_cases.py: {child_id}: controlDict already has a "
                    f"functions block; the wall budget would be ambiguous")
            budget_s = float(child["wall_budget_h"])*3600.0
            # OpenFOAM 13's stopAtClockTime reads stopTime as an INTEGER (time_t): a fractional value is a FatalIOError at
            # the first read (B86 launches 2-3: "expected int64_t, found ... 34999.920000000013"; docket
            # 20261019-1345-20261019-b86-launch23-clockbudget). Whole seconds are written as an integer token by
            # construction; a budget that is not a whole number of seconds is refused, never rounded silently.
            budget_int = int(round(budget_s))
            if abs(budget_s - budget_int) > 1e-6:
                whole_h = int(budget_s // 36) * 36 / 3600.0
                raise ValueError(
                    f"{child_id}: wall_budget_h {child['wall_budget_h']!r} h is {budget_s!r} s, not a whole number "
                    f"of seconds; OpenFOAM's stopAtClockTime reads stopTime as an integer (time_t), so this would be "
                    f"a FatalIOError at start-up. Declare hours whose seconds are whole (for example "
                    f"{whole_h:.2f} h = {int(round(whole_h * 3600))} s)")
            functions_body = (
                "    wallBudget\n    {\n"
                "        type            stopAtClockTime;\n"
                "        libs            (\"libutilityFunctionObjects.so\");\n"
                f"        stopTime        {budget_int:d};\n"
                "        action          writeNow;\n"
                "    }\n"
            )
            # S25 B76-RT: the step-count stop (see S25_RT1_KEYS). stopAtFile watches <case>/stopAfterStep (its own
            # name, stopAtFile.C L81), which scripts/step_stop_watcher.py touches at PHASE_CLOT_DT step=S-1. A name
            # that does not contain the step-1 watcher's, so Allrun's `grep stopWatcher` does not launch that one.
            if "stop_after_step" in child:
                functions_body += (
                    "    stopAfterStep\n    {\n"
                    "        type            stopAtFile;\n"
                    "        libs            (\"libutilityFunctionObjects.so\");\n"
                    "        action          writeNow;\n"
                    "    }\n"
                )
            # THE STEP-1 WATCHER (design 2026-10-02-case-free-shell-throat,
            # rev. 3, S7.3b; red team 03 #3, red team 04 #2). Editing
            # controlDict mid-run does nothing under runTimeModifiable false,
            # so the stop goes through OF-13's stopAtFile function object
            # (src/functionObjects/utilities/stopAt/stopAtFile.C): its default
            # watch file is "$FOAM_CASE/<this object's own name>", i.e.
            # <case>/stopWatcher here, and a background process (launched by
            # Allrun) touches that file once the log shows a non-zero V1 key.
            # ONE block, with wallBudget and the function objects below, or
            # the refusal three lines above would fire on the second write.
            if series.get("step1_watcher"):
                functions_body += (
                    "    stopWatcher\n    {\n"
                    "        type            stopAtFile;\n"
                    "        libs            (\"libutilityFunctionObjects.so\");\n"
                    "        action          writeNow;\n"
                    "    }\n"
                )
                # THE FUNCTION OBJECTS (design S7.5): every time step, so the
                # time series the event trigger reads cannot miss a write.
                for name, patch in (("inletFlux", "inlet"), ("outletFlux", "outlet")):
                    functions_body += (
                        f"    {name}\n    {{\n"
                        "        type            surfaceFieldValue;\n"
                        "        libs            (\"libfieldFunctionObjects.so\");\n"
                        "        writeControl    timeStep;\n"
                        "        writeInterval   1;\n"
                        "        writeFields     no;\n"
                        # OF-13 selects the region by WHICH KEY is present
                        # (NamedEnum::select, NamedEnum.C:86-113: one of
                        # faceZone/patch/patches/sampledSurface, else
                        # FatalIOError) and reads the patch from that key
                        # (surfaceFieldValue.C:617-619). The pre-OF-9
                        # "regionType patch; name <p>;" form selects nothing
                        # and kills foamRun at function-object construction
                        # (functionObjectList.C:159, no try).
                        f"        patch           {patch};\n"
                        "        operation       orientedSum;\n"
                        "        fields          (phi);\n"
                        "    }\n"
                    )
                for name, patch in (("inletP", "inlet"), ("outletP", "outlet")):
                    functions_body += (
                        f"    {name}\n    {{\n"
                        "        type            surfaceFieldValue;\n"
                        "        libs            (\"libfieldFunctionObjects.so\");\n"
                        "        writeControl    timeStep;\n"
                        "        writeInterval   1;\n"
                        "        writeFields     no;\n"
                        # OF-13 selects the region by WHICH KEY is present
                        # (NamedEnum::select, NamedEnum.C:86-113: one of
                        # faceZone/patch/patches/sampledSurface, else
                        # FatalIOError) and reads the patch from that key
                        # (surfaceFieldValue.C:617-619). The pre-OF-9
                        # "regionType patch; name <p>;" form selects nothing
                        # and kills foamRun at function-object construction
                        # (functionObjectList.C:159, no try).
                        f"        patch           {patch};\n"
                        "        operation       areaAverage;\n"
                        "        fields          (p);\n"
                        "    }\n"
                    )
                # PROBE LOCATIONS (design S7.5): (100,25), (120,25), (225,10),
                # (270,10) um -- clear of the disc at t = 0 (P1 spans
                # 139.9-169.9 um), upstream of the taper, at the throat
                # entrance and mid-throat/downstream.
                probe_points = (
                    (100e-6, 25e-6), (120e-6, 25e-6),
                    (225e-6, 10e-6), (270e-6, 10e-6),
                )
                probe_lines = "\n".join(
                    f"            ({px:.6g} {py:.6g} 0)" for px, py in probe_points
                )
                functions_body += (
                    "    probesPU\n    {\n"
                    "        type            probes;\n"
                    "        libs            (\"libsampling.so\");\n"
                    "        writeControl    timeStep;\n"
                    "        writeInterval   1;\n"
                    "        fields          (p U);\n"
                    "        probeLocations\n        (\n"
                    f"{probe_lines}\n        );\n"
                    "    }\n"
                )
            # THE Y GATE'S FLUX OBJECTS (design section 4 gates 2, 3, 5, 6: the per-step inletFlux/outletFlux the instrument is checked against).
            if ext is not None:
                functions_body += y_gate_function_objects()
                # BATCH 86: the wide series' plane flux objects and write windows (movie and be sets on the child's own grids, every interval a multiple of dtMax and >= 20 dtMax).
                if y_series_kind(ext) == "wide":
                    functions_body += y_wide_function_objects(ext, child, series)
                if child["series"] in Y_MM_SERIES:
                    import y_mm
                    functions_body += y_mm.function_objects()
                if FMDT_KEY in child:       # OI-160: the dt replay / step-1 cap (oi160_child_refusal pinned the file); copied beside the dictionaries
                    functions_body += fmdt_function_object(child)
                    shutil.copyfile(CASE / child[FMDT_KEY]["file"], case / FMDT_CASE_FILE)
                    if _sha256_file(case / FMDT_CASE_FILE) != child[FMDT_KEY]["sha256"]:
                        raise ValueError(f"{child_id}: the copied {FMDT_CASE_FILE} is not the pinned table")
            # THE FRAMES (BATCH 68 design section 3): between the full
            # writes, OF-13's writeObjects (src/functionObjects/utilities/
            # writeObjects, in libutilityFunctionObjects: Make/files L15,
            # L19) writes ONLY the reader-derived fields (FRAME_FIELDS_
            # REQUIRED, refused offline if any is missing). writeOption
            # autoWrite: an object is written only if the solver itself
            # writes it (writeObjects.C L69-76), and at a full write time it
            # is left to the full write (L93-98), so no field is written
            # twice. A non-write time gets its uniform/time from
            # writeObjectsBase::write. adjustableRunTime: the frame times
            # enter Time::adjustDeltaT through functionObjects_.
            # timeToNextAction() (Time.C L72-80), as batch 63's 0.2 ms
            # writeInterval did, so the dt sequence is that of a 0.2 ms
            # writer. Only for a child that declares the keys, so every
            # earlier controlDict is byte-identical.
            if "frame_interval_s" in child:
                functions_body += (
                    "    frames\n    {\n"
                    "        type            writeObjects;\n"
                    "        libs            (\"libutilityFunctionObjects.so\");\n"
                    "        objects         ("
                    + " ".join(child["frame_fields"]) + ");\n"
                    "        writeOption     autoWrite;\n"
                    "        writeControl    adjustableRunTime;\n"
                    f"        writeInterval   {float(child['frame_interval_s']):.16g};\n"
                    "    }\n"
                )
            control.write_text(
                ctl_text.rstrip("\n")
                + "\n\nfunctions\n{\n" + functions_body + "}\n")

        # ADAPTIVE TIMESTEP, where the series asks for it.
        #
        # This replaces the two-stage restart. That existed because the peel
        # was happy at dt = 0.02 while advection needs Courant below one, and
        # it bought the separation with three things that are not physics:
        # advection disabled while the clot was ALREADY FREE (run
        # 20260811-195034 debonded all 60 faces at t = 0.08 s and then held the
        # clot in place for another 1.1 s), growth switched off mid-flight, and
        # an unconditional release that asserted detachment instead of
        # resolving it.
        #
        # With adjustTimeStep the solver sizes dt from the flow itself, so one
        # continuous run peels, deforms and transports. maxCo bounds the FLUID
        # Courant; the released clot travels at about half the free stream, so
        # bounding the fluid at 0.5 bounds the phase-field advection below that
        # -- the phase equation is implicit (fvm::div) but Courant still
        # governs its ACCURACY, which is what smeared c_min from -0.997 to
        # -0.145 at Co = 16.2.
        if series.get("adjust_time_step"):
            for key, value in {
                "adjustTimeStep": "yes",
                "maxCo": child.get("max_co", series["max_co"]),      # S33: per child, read only under restart_kind step_halved (restart_probe_refusal refuses it elsewhere on a probe)
                # PER CHILD. Setting deltaT alone is not a time-step control:
                # adjustTimeStep is on, so the solver climbs straight back to
                # the Courant limit within a few steps and the "quarter step"
                # child would run at the same step as its reference. The cap
                # has to move with it.
                "maxDeltaT": float(
                    child.get("max_delta_t_s", series["max_delta_t_s"])
                ),
                # adjustableRunTime, or the writer would miss its interval
                # whenever dt does not divide it and the frames would be
                # unevenly spaced -- which matters when the whole point is
                # watching something move.
                "writeControl": "adjustableRunTime",
            }.items():
                add_or_replace_entry(control, key, value)

        fixed_dt_controldict_apply(control, child_id, child)       # restart_kind fixed_dt: adjustTimeStep no, deltaT = the key (after the series' adaptive block, read back)
        adaptive_dt_controldict_check(control, child_id, child)    # restart_kind adaptive_dt: the series' adaptive step, read back
        rt1_controldict_apply(control, child_id, child)
        y_gate_controldict_apply(control, child_id, child, series, ext)
        # R3: the interval rule on the FINAL controlDict of every child outside the closed legacy list (the wide children were already checked in y_wide_controldict_apply; the same rule, run twice).
        interval_rule_child_refusal(control, child_id, child.get("max_delta_t_s", series.get("max_delta_t_s")))

        solution = case / "system" / "fvSolution"

        # A BENT MESH NEEDS NON-ORTHOGONAL CORRECTION, AND THIS CASE SHIPS
        # ZERO. That is correct for the orthogonal Cartesian block every other
        # child runs on, and it is a divergence risk on a throat child:
        # apply_throat.py scales y, which tilts the top of each cell against
        # its own height and skews cells by ~34 deg at a 100 um taper. With no
        # corrector the pressure equation carries that error uncorrected.
        # The skew is bounded above at build time (see the taper block); this
        # supplies the correction for what remains.
        if ext is not None:
            add_or_replace_entry(solution, "nNonOrthogonalCorrectors", int(series["non_orthogonal_correctors"]))
        if g.get("throat_height_m") is not None:
            add_or_replace_entry(solution, "nNonOrthogonalCorrectors", 2)
            # apply_throat.py reads this, not the controls file: the profile
            # has to travel WITH the case into Colab, and a case that carries
            # its own geometry cannot be bent with somebody else's numbers.
            (case / "constant" / "throatProfile.json").write_text(
                json.dumps(
                    {
                        "channel_height_m": g["channel_height_m"],
                        "throat_height_m": g["throat_height_m"],
                        "taper_start_x_m": g["taper_start_x_m"],
                        "taper_length_m": g["taper_length_m"],
                    },
                    indent=1,
                )
                + "\n"
            )

        # THE EULERIAN PATH NEEDS A DIFFERENT LINEAR-ALGEBRA CONFIGURATION,
        # and run 20260817-223437 proved it three ways in one log.
        #
        # (1) `Us` was declared PCG/DIC, which is a SYMMETRIC solver. Under
        #     eulerianSolid, solvePassiveDisplacement() builds
        #     ddt(Us) + div(phi,Us) - Sp(div(phi),Us) == U, and the div term
        #     makes that matrix ASYMMETRIC:
        #         "Unknown asymmetric matrix solver PCG"
        #     Fatal, after the be solves had already run. The non-Eulerian Us
        #     equation is symmetric, so PCG is correct there and is left alone.
        #
        # (2) `be` stalled: twelve solves in the only timestep that ran, each
        #     hitting maxIter 1000 with the residual pinned at 2.625e-07 and
        #     not moving at all. symGaussSeidel smoothing makes no progress on
        #     this matrix at this size. PBiCGStab with DILU is the standard
        #     choice for an advection-dominated asymmetric system and changes
        #     only HOW the linear system is solved, not the discretisation.
        #     The tolerance drops from the slab gate's 1e-14 -- which was set
        #     for a 800-cell periodic slab and is not reachable here -- to the
        #     1e-12 every other field in this case already uses.
        #
        # (3) `nOuterCorrectors` was 60, and 60 is the FSI number. The Eulerian
        #     path has ONE velocity, sets couplingIters_ = 1 and marks itself
        #     converged, so those correctors iterate a coupling that no longer
        #     exists. Leaving them would have measured the Eulerian solve
        #     wrapped in the very loop the reformulation removes -- and the
        #     speedup is the number this stage exists to produce. The slab
        #     gate that qualified the formulation ran nOuterCorrectors 1.
        for key, block in {
            "Us": "solver smoothSolver; smoother symGaussSeidel; "
                  "tolerance 1e-12; relTol 0;",
            "be": "solver PBiCGStab; preconditioner DILU; "
                  "tolerance 1e-12; relTol 0;",
        }.items():
            for name in (key, key + "Final"):
                text = solution.read_text()
                pattern = re.compile(
                    rf"(?m)^(\s*){re.escape(name)}\s*\{{[^}}]*\}}"
                )
                if not pattern.search(text):
                    raise ValueError(
                        f"{child_id}: no {name} block to replace in "
                        f"{solution}; the template changed shape"
                    )
                solution.write_text(
                    pattern.sub(rf"\g<1>{name} {{ {block} }}", text, count=1)
                )

        # 1 is the default on the Eulerian path for the reason in (3), but it
        # is now overridable per child. Run 20260818-081527 left a live
        # suspicion against it: with one outer corrector, c is advected on a
        # velocity lagged by a step and the c-U-be coupling is never iterated
        # within the step. diag_xu_base drifted to c = -1.029 -- the visible
        # noise in the q animation -- while nogrowth, sweeps10 and dt4 all
        # stayed bounded, their minimum over the whole run being the initial
        # condition. That is a DIFFERENT defect from the det(be) drift, which
        # those same three children did not move at all, and it needs its own
        # arm rather than being assumed away.
        outer = child.get("n_outer_correctors")
        if outer is None:
            outer = 1
        replace_entry(solution, "nOuterCorrectors", whole_count(outer, child_id, "n_outer_correctors"))
        # S17 B (design 2B): the PISO corrector count per child -- 6 with
        # final_relaxation_unity, 2-4 in the named discriminators. Absent,
        # the shared coupling number, so every earlier child is unchanged.
        replace_entry(solution, "nCorrectors",
                      whole_count(child.get("n_correctors", coupling["nCorrectors"]), child_id, "n_correctors"))
        mural_gen.replace_relaxation(solution, "p", coupling["pRelaxation"])
        mural_gen.replace_relaxation(solution, "U", coupling["URelaxation"])

        # S39 (design 2026-11-24-S39-be-transport-strict-bounds sec. 3): the
        # solver builds the be convection in code (upwind plus the limited
        # correction) and reads no div(phi,be) entry, so the line is deleted.
        # A pre-S39 library (SOLVER_LIBRARIES) still reads it and keeps
        # exactly the template's `Gauss upwind`. Each is read back.
        schemes = case / "system" / "fvSchemes"
        be_line = re.compile(r"(?m)^[ \t]*div\(phi,be\)[ \t]+([^;\n]+);[ \t]*\n")
        found = be_line.findall(schemes.read_text())
        if found != ["Gauss upwind"]:
            raise ValueError(
                f"{schemes}: the template must hold exactly one `div(phi,be) "
                f"Gauss upwind;` line (S39), found {found!r}"
            )
        pinned = child.get("solver_library") in SOLVER_LIBRARIES
        if not pinned:
            schemes.write_text(be_line.sub("", schemes.read_text(), count=1))
        got = be_line.findall(schemes.read_text())
        if got != (["Gauss upwind"] if pinned else []):
            raise ValueError(
                f"{schemes}: div(phi,be) readback {got!r}; S39 wants "
                f"{'exactly Gauss upwind (pre-S39 library)' if pinned else 'no line'}"
            )



        # S14: the rupture label's linear solver, ONLY for a child that
        # solves it, so every other child's fvSolution is byte-identical. The
        # same insertion the nP entry uses, refused rather than skipped if the
        # template's anchor is gone. It is shell_'s class of equation (the
        # same shared operator on the same carrier), so it takes shell's
        # solver, $c.
        if child["series"] in Y_MM_SERIES:      # 06 section 2: bounded Gauss limitedLinearV 1 on both momentum divergences, in this series only; the written file read back
            import y_mm
            schemes = case / "system" / "fvSchemes"
            schemes.write_text(y_mm.apply_schemes(schemes.read_text()))
            y_mm.schemes_check(schemes.read_text())
        rupture = True
        solution_text = solution.read_text()
        if not re.search(r"(?m)^\s*ruptured\s*\{", solution_text):
            entry = (
                "    // S14: the rupture label, carried with the material "
                "like shell.\n"
                "    ruptured { $c; }\n"
                "    rupturedFinal { $c; relTol 0; }\n"
            )
            patched, count = re.subn(
                r"(?m)^\}\n\nPIMPLE", entry + "}\n\nPIMPLE",
                solution_text, count=1)
            if count != 1:
                raise SystemExit(
                    "child %s: could not place the ruptured solver entry "
                    "in fvSolution -- the `}\\n\\nPIMPLE` anchor is gone, "
                    "and a silent skip would fatal in Colab"
                    % (child.get("child_id"),)
                )
            solution.write_text(patched)
        # S16 C: the partition's three linear solvers, ONLY for a child that
        # carries it, placed exactly as the ruptured entry is. They are
        # thetaC's class of equation (the same conservative upwind matrix on
        # the same carrier), so they take thetaC's solver, $c.
        partition = True
        solution_text = solution.read_text()
        if not any(re.search(rf"(?m)^\s*{f}\s*\{{", solution_text)
                   for f in S16_PARTITION_FIELDS):
            entry = (
                "    // S16: the damage partition of the network content, "
                "carried like thetaC.\n"
                + "".join(
                    f"    {f} {{ $c; }}\n    {f}Final {{ $c; relTol 0; }}\n"
                    for f in S16_PARTITION_FIELDS)
            )
            patched, count = re.subn(
                r"(?m)^\}\n\nPIMPLE", entry + "}\n\nPIMPLE",
                solution_text, count=1)
            if count != 1:
                raise SystemExit(
                    "child %s: could not place the damage-partition solver "
                    "entries in fvSolution -- the `}\\n\\nPIMPLE` anchor "
                    "is gone, and a silent skip would fatal in Colab"
                    % (child.get("child_id"),)
                )
            solution.write_text(patched)

        # S16 E (H-P4, em65 only): the final PIMPLE iteration relaxes neither
        # U nor p. OpenFOAM 13 looks up "<name>Final" on the final iteration
        # (GeometricField::relax -> relaxField("pFinal"), fvMatrix::relax ->
        # relaxEquation("UFinal")); with no entry it falls back to the
        # non-final factors, 0.7 and 0.3, on EVERY step. Dictionary-only.
        if child.get("final_relaxation_unity"):
            solution_text = solution.read_text()
            if re.search(r"(?m)^\s*(UFinal|pFinal)\s+[0-9]", solution_text):
                raise SystemExit(
                    "child %s: fvSolution already declares a UFinal/pFinal "
                    "relaxation factor; final_relaxation_unity would be "
                    "ambiguous" % (child.get("child_id"),))
            patched, n_p = re.subn(
                r"(?m)^(\s*fields\s*\{\s*\n\s*p\s+[^;]+;\n)",
                lambda m: m.group(1) + "        pFinal 1;\n",
                solution_text, count=1)
            patched, n_u = re.subn(
                r"(?m)^(\s*equations\s*\{\s*\n\s*U\s+[^;]+;\n)",
                lambda m: m.group(1) + "        UFinal 1;\n",
                patched, count=1)
            if n_p != 1 or n_u != 1:
                raise SystemExit(
                    "child %s: could not place pFinal/UFinal in fvSolution's "
                    "relaxationFactors (fields p %d, equations U %d) -- the "
                    "template layout changed, and a silent skip would ship "
                    "em64 under em65's name"
                    % (child.get("child_id"), n_p, n_u))
            solution.write_text(patched)
        # S17 A: the pending fibre's two carried contents, placed as the
        # partition's are, with thetaC's solver (the same conservative upwind
        # matrix on the same carrier). S17 C: the Vs predictor's solver --
        # asymmetric M-matrix, so smoothSolver (U's) or PBiCGStab.
        fibre = True
        implicit_tangent = True
        solution_text = solution.read_text()
        entry = ""
        if any(re.search(rf"(?m)^\s*{f}\s*\{{", solution_text)
               for f in S17_FIBRE_FIELDS):
            raise SystemExit(
                "child %s: fvSolution already declares a pending-fibre "
                "solver; the template changed" % (child.get("child_id"),))
        # S17b section 8 a: the passengers run P2's fixed entry
        entry += (
            "    // S17 A: the pending fibre's contents, carried with "
            "thetaPending (S17b section 8 a: its fixed entry).\n"
            + "".join(
                f"    {f} {S17B_FIXED_SWEEP_ENTRY}\n"
                f"    {f}Final {S17B_FIXED_SWEEP_ENTRY}\n"
                for f in S17_FIBRE_FIELDS)
        )
        if re.search(r"(?m)^\s*Vs\s*\{", solution_text):
            raise SystemExit(
                "child %s: fvSolution already declares Vs; the "
                "template changed" % (child.get("child_id"),))
        vs_solver = str(child.get("vs_linear_solver", S17_VS_SOLVERS[0]))
        # Refuse rather than substitute (report 14): the branch below writes
        # PBiCGStab for any value but smoothSolver, so PCG -- invalid on this
        # asymmetric matrix -- would otherwise run silently as PBiCGStab.
        if vs_solver not in S17_VS_SOLVERS:
            raise SystemExit(
                "child %s: vs_linear_solver %r is not one of %s; the Vs "
                "matrix is asymmetric, so PCG is never valid"
                % (child.get("child_id"), vs_solver, S17_VS_SOLVERS))
        vs_body = (
            "solver smoothSolver; smoother symGaussSeidel;"
            if vs_solver == "smoothSolver"
            else "solver PBiCGStab; preconditioner DILU;"
        )
        entry += (
            "    // S17 C: the Vs predictor (asymmetric M-matrix).\n"
            f"    Vs {{ {vs_body} tolerance 1e-12; relTol 0; }}\n"
            "    VsFinal { $Vs; relTol 0; }\n"
        )
        patched, count = re.subn(
            r"(?m)^\}\n\nPIMPLE", entry + "}\n\nPIMPLE",
            solution_text, count=1)
        if count != 1:
            raise SystemExit(
                "child %s: could not place the S17 solver entries in "
                "fvSolution -- the `}\\n\\nPIMPLE` anchor is gone"
                % (child.get("child_id"),))
        solution.write_text(patched)
        # S17b A1 (V1): the taut share's solver, and the SAME fixed-sweep
        # entry for the pending content and the taut share (the solver
        # refuses anything else: theta_T <= theta_P exactly, 06).
        slack_v1 = str('v1') == "v1"
        solution_text = solution.read_text()
        old_pend = ("    thetaPending { $c; }\n"
                    "    thetaPendingFinal { $c; relTol 0; }\n")
        if solution_text.count(old_pend) != 1:
            raise SystemExit(
                "child %s: the S16 thetaPending entries are not where the "
                "S17b fixed-sweep rewrite expects them" % (child.get("child_id"),))
        if re.search(r"(?m)^\s*thetaTaut\s*\{", solution_text):
            raise SystemExit(
                "child %s: fvSolution already declares thetaTaut; the "
                "template changed" % (child.get("child_id"),))
        new_pend = (
            "    // S17b A1 and section 8 a: the pending content, its taut "
            "share and the two passengers\n"
            "    // run ONE fixed-sweep entry (theta_T <= theta_P exactly; "
            "the solver refuses anything else).\n"
            + "".join(f"    {f} {S17B_FIXED_SWEEP_ENTRY}\n"
                      for f in ("thetaPending", "thetaPendingFinal",
                                "thetaTaut", "thetaTautFinal")))
        solution.write_text(solution_text.replace(old_pend, new_pend))
        verify_linear_solvers_exist(
            solution, core_shell, eulerian_solid, rupture=rupture,
            partition=partition, fibre=fibre,
            implicit_tangent=implicit_tangent, slack_v1=slack_v1)
        verify_platelet_carrier_scheme(case / "system" / "fvSchemes")

        (case / "case.foam").write_text("")

        spec = {
            "child_id": child_id,
            # The mural initialiser accepts this experiment name; it draws the
            # same one-sided cap for all three of them.
            "experiment": "planar_mural_detachment",
            "series": child["series"],
            "role": child.get("role", series["question"]),      # a child-level role is the plug children's own text (y_gate_child_refusal); no child, no change
            "wall_shear_rate_1_s": gamma,
            "mean_velocity_m_s": u_mean,
            "G_pa": s25_g_pa(child),
            "k0p_m2": child["k0p_m2"],
            "wall_condition": series["wall_condition"],
            "adhesive_strength_pa": child["adhesive_strength_pa"],
            "growth": growing,
            "alpha_m2_s": alpha_used,
            "alpha_physiological_m2_s": growth["alpha_m2_s"],
            "growth_rate_multiplier": growth_multiplier,
            "delta_t_s": float(child.get("delta_t_s", series["delta_t_s"])),
            "end_time_s": end_time,
            "expected_steps": series["steps"],
            "write_interval_s": write_interval,
            "geometry": g,
            "clot": clot,
            "Gc_j_m2": child.get("Gc_j_m2") or fixed["Gc_j_m2"],
            "core_shell": core_shell,
            "G_core_pa": child.get("G_core_pa"),
            # The REALISED core toughness, not the declared one. The
            # source-33 child declares neither, and the report has to state
            # the 5.547 J/m2 it actually ran with rather than a null that
            # reads as "no toughness was set".
            "Gc_core_j_m2": (
                child.get("Gc_core_j_m2")
                or (child.get("Gc_j_m2") or fixed["Gc_j_m2"])
            ),
            "k0p_core_m2": child.get("k0p_core_m2"),
            # tear_measurement locates the tear by Dg > DgDetach, so the
            # threshold has to travel with the child rather than being
            # re-guessed downstream.
            "DgDetach": fixed["DgDetach"],
            # THE ANCHOR, IN THE MANIFEST. Recorded so the assessor can check
            # that the case a child ran actually carried the anchor its
            # child_id claims, instead of trusting the id.
            "release_support_limit": float(
                child.get("release_support_limit", 0.0)
            ),
            "bond_hold_dilation": int(child.get("bond_hold_dilation", -1)),
            "bond_hold_penalty": float(child.get("bond_hold_penalty", 0.0)),
            # No transport_stage key: the restart is gone and nothing reads it.
            # Leaving a dead field in matrix.json invites the next reader to
            # believe a two-stage run still happens.
            "adjust_time_step": bool(series.get("adjust_time_step")),
            "max_co": child.get("max_co", series.get("max_co")),
            # S25 section 2F: the S_t this child's dictionary was written with.
            "time_scale": _time_scale,
        }
        # S16: what the solver's PHASE_CLOT_S16_CONFIG line must echo (the
        # config gate), and the two run-control keys -- ONLY for a child that
        # names an S16 key, so every earlier child.json is byte-identical.
        _s16_keys = ("damage_transport", "skeleton_floor_basis",
                     "network_pressure_damage", "network_release_time_s",
                     "network_damage_progressive")
        _term = True
        _prog = bool(True)
        spec["s16"] = {
            "networkCriticalStretch": float(
                child.get("network_critical_stretch", 2.8)),
            "networkReleaseTime": float(
                child.get("network_release_time_s", 3.3e-4)) * _time_scale,
            "networkDamageOnsetStretch": float(
                child.get("network_damage_onset_stretch", 2.105)),
            "networkDamageStretchScale": float(
                child.get("network_damage_stretch_scale", 1.0)),
            "releaseLaw": ('progressive+terminal'),
        }
        if child.get("final_relaxation_unity"):
            spec["final_relaxation_unity"] = True
        if "wall_budget_h" in child:
            spec["wall_budget_h"] = float(child["wall_budget_h"])
        # S17: what PHASE_CLOT_S17_CONFIG must echo, the corrector count and
        # the discriminator role -- ONLY for a child that names an S17 key,
        # so every earlier child.json is byte-identical.
        _s17_keys = ("elastic_coupling", "n_correctors", "s17_discriminator",
                     "vs_linear_solver")
        spec["s17"] = {
            "pendingForm": ('fibre'),
            "nCorrectors": int(child.get("n_correctors",
                                         coupling["nCorrectors"])),
        }
        # S17b: what PHASE_CLOT_S17B_CONFIG must echo -- ONLY for a child
        # that names an S17b key, so every earlier child.json is identical.
        if "network_pressure_weight" in child:
            spec["s18"] = {
                "networkPressureWeight": str(child["network_pressure_weight"]),
            }
        if any(k in child for k, _d, _a in S18P_SWITCHES):
            spec["s18p"] = {"projSiteLog": str(child.get("proj_site_log", "no"))}
        # S26 D7: what PHASE_CLOT_S26_CONFIG must echo -- ONLY for a child that names be_accuracy_epsilon, so every earlier
        # child.json is byte-identical. Read by assess_case.s26_report (GATE S26-EPS; absent means the default 1e-2).
        if S26_EPS_KEY in child:
            spec["s26"] = {"beAccuracyEpsilon": float(child[S26_EPS_KEY])}
        if any(k in child for k in S19_KEYS):
            spec["s19"] = {
                "momentumPressureCoupling": str(
                    child.get("momentum_pressure_coupling", "segregated")),
                "networkViscosity": str(child.get("network_viscosity", "none")),
                "networkViscosityTau": float(child.get("tau_v_s", 2.5e-4)) * _time_scale,
            }
        # S22: what the PHASE_CLOT_S19_CONFIG echo must show, and (A0) which
        # library the child runs on -- ONLY for a child that names an S22 key,
        # so every earlier child.json is byte-identical. Read by
        # scripts/s22_validation_compare.py.
        if any(_k in child for _k, _d in S22_KEYS):
            spec["s22"] = {_k: child[_k] for _k, _d in S22_KEYS if _k in child}
        if "solver_library" in child:
            spec["solver_library"] = str(child["solver_library"])
        if any(_k in child for _k, _d in S23_KEYS):
            spec["s23"] = {_k: float(child[_k]) for _k, _d in S23_KEYS if _k in child}
        if "sensitivity_limit" in child:
            spec.setdefault("s23", {})["sensitivity_limit"] = str(child["sensitivity_limit"])
        if "rho_kg_m3" in series:
            spec["plasma"] = {"rho_kg_m3": series["rho_kg_m3"],
                              "nu_m2_s": series["nu_m2_s"]}
        if series.get("flow_axis"):
            spec["pressure_driven"] = bool(series.get("pressure_driven"))
            spec["declared_mean_velocity_m_s"] = child["mean_velocity_m_s"]
        if "release_core_exempt" in child:
            spec["release_core_exempt"] = bool(child["release_core_exempt"])
        if child.get("platelet_transport_only"):
            spec["platelet_transport_only"] = True
            spec["platelet_inlet_density_m3"] = float(
                child.get("platelet_inlet_density_m3",
                          child.get("platelet_number_density_m3", 0.0)))
        if dome_margins is not None:
            spec["dome_floors"] = dome_margins
        if disc_margins is not None:
            spec["disc_floors"] = disc_margins
        if "seed_theta_peak" in child:
            # V21-8 (S20 V5): the seeded q < 0 test. 0/thetaC and 0/thetaH are
            # patched after the initialiser and seed_stage2_content.py have run;
            # Allrun calls seed_theta_peak.py when this file exists (the pattern
            # of constant/throatProfile.json).
            _sd = child["seed_theta_peak"]
            _tref = float(child["skeleton_volume_fraction"])
            if set(_sd) != {"theta", "cells"} or not float(_sd["theta"]) > _tref \
                    or int(_sd["cells"]) < 1:
                raise ValueError(
                    f"{child_id}: seed_theta_peak needs exactly theta and cells, with "
                    f"theta above skeleton_volume_fraction {_tref} (so q = 1 - theta/"
                    f"theta_ref < 0) and cells >= 1; got {_sd!r}")
            _sd = {"theta": float(_sd["theta"]), "cells": int(_sd["cells"]),
                   "theta_ref": _tref}
            (case / "constant" / "seedTheta.json").write_text(
                json.dumps(_sd, indent=1) + "\n")
            spec["seed_theta_peak"] = _sd
        # S25 B76-RT: what Allrun, restart_driver.py and step_stop_watcher.py read from child.json (only a child that names them).
        for _k in S25_RT1_KEYS + RESTART_PROBE_KEYS + (RESTART_KIND_KEY, FIXED_DT_KEY, STATE_RELEASE_KEY, REPEATS_KEY, CLOCK_STOP_KEY, RESISTANCE_ARM_KEY) + PROBE_ARM_ONLY_KEYS + (S46_PROBE_KEY, S46_ARM_KEY, S47_ARM_KEY, S47_PASSES_KEY, S47_DUMP_KEY, S48_ARM_KEY, TEAR_MEASURE_KEY, CHAIN_KEY, DRIVE_KEY, TEAR_LAYER_KEY) + ("movie_extra_fields",):       # restart_kind: read by restart_driver.py (S33); fixed_delta_t_s: its fixed_dt key (restart_driver and assess_case read it)
            if _k in child:
                spec[_k] = child[_k]
        if child.get(RESTART_KIND_KEY) == PROBE_ARM_KIND and child.get("tau_v_s") != spec_by_id[child["restart_source_child"]].get("tau_v_s"):
            spec["tau_v_s"] = child["tau_v_s"]      # probe_arm: the declaration that restart_driver.py reads to let networkViscosityTau differ (only the arm whose tau_v_s differs from the source's)
        if child.get(RESTART_KIND_KEY) in (S46_ARM_KIND, S48_ARM_KIND):
            spec["skeleton_law"], spec["skeleton_law_coeffs"] = child["skeleton_law"], json.loads(json.dumps(child["skeleton_law_coeffs"]))      # s46_arm: the declarations restart_driver.py's _mask_s46_arm ties the dictionary differences to
        s26_check_json(spec, child)
        if ext is not None:
            spec["y_gate"] = json.loads(json.dumps(ext))
            spec["non_orthogonal_correctors"] = int(series["non_orthogonal_correctors"])
            if plug_block is None:
                spec["clot"] = {"shape": "none", "why": "flow only: the Y gate carries no clot (c = +1 everywhere, y_initialise.py)"}
            elif y_series_kind(ext) == "wide":
                spec["y_gate"]["plug"] = json.loads(json.dumps(plug_block))
                spec["clot"] = dict(plug_block, why="the wide stadium clot of BATCH 86 (design 2026-10-18-case-y-wide-clot-nofriction.md section 1), fluid on every side by the row rule, "
                                                    "drawn by scripts/y_gate/y_initialise.py (y_plug.py); the fluid rows are measured on the generated q")
            else:
                spec["y_gate"]["plug"] = json.loads(json.dumps(plug_block))
                spec["clot"] = dict(plug_block, why="the free occlusive plug of design 2026-10-14-case-symmetric-y-plug.md section 4, drawn by scripts/y_gate/y_initialise.py (y_plug.py)")
            if y_series_kind(ext) == "wide":
                # BATCH 86: what the scorer and the card read of the wide child: its drive, its schedule and the priced output, the two outlet planes with the faces each selects on the replica.
                spec["write_plan"] = y_wide_write_plan(child, series, cells)
                spec["wide"] = {**({} if mm_fan else {"inlet_pressure_m2_s2": float(child["inlet_pressure_m2_s2"])}), "outlet_u": "zeroGradient", "end_time_s": float(end_time), "write_interval_s": float(write_interval),
                                "write_schedule": json.loads(json.dumps(y_wide_windows(child))), "stop_after_step": child.get("stop_after_step"),
                                "outlet_planes": [dict(pl, flux_object=pl["flux_object"], n_faces_replica=n["n_faces"]) for pl, n in zip(y_wide_planes(ext), y_wide_plane_counts(ext))]}
        if mm_fan:      # Y_MM: the role, the seed and the drive as written (child.json `mm`); NO per-child inlet pressure exists for a fanPressure child (RT08 #2)
            spec["mm_role"], spec[Y_MM_SEED_KEY] = child["mm_role"], child[Y_MM_SEED_KEY]
            # Retain the effective inlet resistance supplied to the field writer,
            # including the zero inlet resistance of a distal-resistance arm.
            spec["mm"] = y_mm_child_json(series, {**_dm, "R_fan": mm_fan[1]}, child["mm_role"], child[Y_MM_SEED_KEY])
        dictionary_key_refusal(case / "constant" / "phaseClotProperties")
        if child.get("solver_library") in SOLVER_LIBRARIES:
            # S22 section 7 arm A0 / S23 section 7 arm (1'): Allrun sources this before foamRun.
            (case / "child.env").write_text(solver_library_env(child["solver_library"]))
        (case / "child.json").write_text(json.dumps(spec, indent=2) + "\n")
        matrix.append(spec)

    order = {'throat_embolus': 21,
    'xu2017_fig5': 22,
    'throat_free_shell': 23,
    's25_5a': 24,
    's25_ygate': 25,
    's25_ys794': 26,
    's25_ys850': 27,
    's25_ys794_plug': 28,
    's25_ys850_plug': 29,
    's262_wideclot': 30,
    'y_mm': 31,
    'y_mca': 32,
    'y_mcu': 33,
    'ax_ret': 34,
    'y_mca_2h': 35}
    missing = {c["series"] for c in controls["children"]} - set(order)
    if missing:
        raise ValueError(f"no run order declared for series {sorted(missing)}")
    within = {'em76_G4_s18': 16,
    'em78_G4_s18p_ctl': 21,
    'em79_G4_s18p_Cnp': 22,
    'xu5_g250': 17,
    'xu5_g500': 18,
    'xu5_g1000': 19,
    'xu5_g2000': 20,
    'fsf_G40_klo_v250': 1,
    'fsf_G4_kxu_v250': 2,
    'fsb_G40_klo_rest': 3,
    'fs_G40_klo_rest_seg': 4,
    'em78_id': 25,
    'xu5_id': 21,
    'fsf_G4_kxu_r3_40': 5,
    'fsf_G4_kxu_nor3_40': 6,
    'fsf_G4_kxu_seedq': 0,
    # BATCH 71: A0 (the cheap control) first, then the case 1 arms, then case 2.
    'S22v_G40_A0': 30,
    'S22v_G40_A': 31,
    'S22v_G40_E': 32,
    'S22v_G40_B': 33,
    'S22v_G40_C': 34,
    'S22v_G40_D': 35,
    'S22v_G4_A': 36,
    'S22v_G4_C': 37,
    # BATCH 72: the matrix order is (1), (1'), (2), (3); the notebook's pairs follow it.
    'S23v_G4_r3': 40,
    'S23v_G4_r3_S22': 41,
    'S23v_G4_nor3': 42,
    'S23v_G40': 43,
    # BATCH 73: the production pair, loose first (it is the shorter run), after the BATCH 72 arms.
    'P73_G4_r3_40': 50,
    'P73_G40_40': 51,
    # BATCH 74: the one diagnostic child, after the BATCH 73 pair.
    'D74_refI': 60,
    # BATCH 75: the re-run of the diagnostic child on rev. 3.1, after D74_refI.
    'D75_refI': 61,
    # B76-OFF: the baseline arm first, then the S25 arm (the pair is compared B against A).
    'B76_OFF_A': 62,
    'B76_OFF_B': 63,
    # B76-5a: the arteriole smoke pair, tangent CFL first, then dt/2.
    'S25_5a_tan': 70,
    'S25_5a_tan_half': 71,
    # B76-RT: each pair A then B (one session, in order). The runner runs a launch's children in MATRIX order, never in the order BATCHES[76] names them, so this table
    # IS the order of B76's third session: RT_P73_A, RT_P73_B (throat_free_shell, earlier series), then RT_5a_A, RT_5a_B (47 steps each against the smoke's ~1.4e3, so they run FIRST and
    # a failed restart gate costs minutes), then S25_5a_tan, S25_5a_tan_half (series s25_5a, within 70 and 71 above). 66 and 67 are below 70 on purpose.
    'RT_P73_A': 64,
    'RT_P73_B': 65,
    'RT_5a_A': 66,
    'RT_5a_B': 67,
    # BATCH 78 (ONE session, sequential): OFF_A then OFF_B, the S25.1 control pair, then the 5a restart pair. Series throat_free_shell (23) runs before s25_5a (24) whatever the numbers
    # below say, so a P73 restart pair (series throat_free_shell) would run BEFORE the 5a pair; these numbers only order within a series.
    'B78_OFF_A': 80,
    'B78_OFF_B': 81,
    'B78_CTL_1': 82,
    'B78_CTL_2': 83,
    'B78_RT_5a_A': 90,
    'B78_RT_5a_B': 91,
    # BATCH 86 (the wide clot), within the series (design section 7): launch 1 = the two gates then the two dry runs, launch 3 = W_281. (W_35, launch 2, was REMOVED from the controls
    # 2026-10-21, design 2026-10-21-case-w281-soft.md C1; the numbers of the others are unchanged.)
    'W_GATE_35': 1,
    'W_GATE_281': 2,
    'W_DRY_35': 3,
    'W_DRY_281': 4,
    'W_281': 6,
    # S28 R5: the restart probe (launch 4) after the production child; it restarts the S27 tarball's state of W_281. (W_RS_35, launch 5, was REMOVED 2026-10-21.)
    'W_RS_281': 7,
    # design 2026-10-21-case-w281-soft.md: the 10x softer W_281 (launch 6), last: it starts only after the W_RS_281 probe passes.
    'W_281_SOFT': 8,
    'MM_STEADY': 1,
    'MM_GATE': 2,
    'MM_LT': 3,
    'MCA_STEADY': 1,
    'MCA_GATE': 2,
    'MCA_S29': 3,
    # the fixed_dt probe (design 2026-11-19-probe-held-clot-fixed-dt.md section 1, rev. 3): the warm-up first (BATCH 92), then FD_8, FD_7, FD_6 (BATCH 94, tarball restarts of FD_W's returned write: the order no longer
    # carries a dependence, it fixes the launch order of the readers). The ids sort as FD_6 < FD_7 < FD_8 < FD_W, so the order is stated here.
    'FD_W': 4,
    'FD_8': 5,
    'FD_7': 6,
    'FD_6': 7,
    # S37 run 1 (BATCH 95): launch 1 = the four fixed-step readers then S37_FREE, launch 2 = the shipped free-step control then the index-3373 pair, launch 3 = the start-up pair.
    'S37_8': 8,
    'S37_7': 9,
    'S37_2': 10,
    'S37_6': 11,
    'S37_FREE': 12,
    'B_FREE': 13,
    'S37_FREE_3373': 14,
    'B_FREE_3373': 15,
    'START_S37': 16,
    'START_B': 17,
    # late-slide probe (BATCH 96): launch 1 = the two gates, launch 2 = the two ctrl/A arms, launch 3 = B_TV2, launch 4 = CTRL36; the matrix order must equal the notebook's session order (dry_run ONE_CORE assert).
    'CTRL37_G': 18,
    'A_FT0_G': 19,
    'CTRL37': 20,
    'A_FT0': 21,
    'B_TV2': 22,
    'CTRL36': 23,
    'MCU_STEADY': 1,
    'MCU_GATE': 2,
    'MCU_S29': 3,
    # S40 gate batch (BATCH 98, design 2026-11-26-S40 Amendment 1): ONE launch, the two reference children first, then the S40 build; the matrix order must equal the notebook's session order.
    'S40_REF_A': 10,
    'S40_REF_B': 11,
    'S40_NEW': 12,
    # S46 stage 2 cost gate (BATCH 109 launch 1; design 2026-12-06-S46-stage2-fibre-network-production.md section 10.1): the interleave B1 - A' - B2 - A0 - B0' is the design's ORDER (the controls bracket A' by the two today's-law controls; ids alone would sort A0 < AP < B0P < B1 < B2).
    # The runner runs a launch's children in MATRIX order; scripts/check_s48_arm_children.py and dry_run's one_core_launch hold it. S48_AT closes launch 1; S48_G4S, S48_G4C, S48_G4P and S48_AR are launches 2, 3, 4 and 5 and S5_2 is BATCH 110 launch 1 (each alone in its session: the cold children cannot share a restart session).
    'S48_B1': 10,
    'S48_AP': 11,
    'S48_B2': 12,
    'S48_A0': 13,
    'S48_B0P': 14,
    'S48_AT': 15,
    'S48_G4S': 16,
    'S48_G4C': 17,
    'S48_G4P': 18,
    'S48_AR': 19,
    'S5_2': 20}
    # S17 (design section 6): the mechanical control check, before anything
    # is ordered for launch. The controls-entry half runs for every pair; the
    # child.json half for the pairs whose control is built in this run
    # (s17_control_check; fix round 13c).
    s18p_parent_check({c["child_id"]: c for c in controls["children"]})
    fsf_parent_check({c["child_id"]: c for c in controls["children"]})
    s48_card_pair_check({c["child_id"]: c for c in controls["children"]})
    # Xu (design section 1): each child is em76 but for the design's keys.
    xu_parent_check({c["child_id"]: c for c in controls["children"]})
    if R5_DEFERRED:
        raise ValueError(R5_DEFERRED[0])
    matrix.sort(key=lambda s: (order[s["series"]],
                               within.get(s["child_id"], 0),
                               s["child_id"]))
    (RUNS / "matrix.json").write_text(json.dumps(matrix, indent=2) + "\n")
    print(f"generated {len(matrix)} main-case children")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, KeyError, TypeError, json.JSONDecodeError) as error:
        raise SystemExit(f"create_cases.py: {error}")
