#!/usr/bin/env python3
"""The text of the Y_MM series that is not the clot solver's (design research/designs/2026-11-09-case-y-mm-clot.md sections 1-5): the resistive inlet's boundary entry and its
read-back, the limitedLinearV momentum scheme, the three inlet function objects the BC identity G4 reads, and the stock steady case MM_STEADY (stock `incompressibleFluid`,
SIMPLE) as dictionaries. PURE TEXT, STANDARD LIBRARY ONLY: the generator and the dry run import it under plain python3; nothing here touches a case directory.

OPENFOAM-13 FACTS READ IN /Volumes/OpenFOAM-13/source (not remembered):
  * fanPressureFvPatchScalarField.C (updateCoeffs): `volFlowRate = sign gSum(phi)` with sign -1 for `direction in`, `dp0 = fanCurve(max(volFlowRate, 0))`,
    p_face = p0 - sign dp0 - 0.5 neg(phi) |U|^2 = p0 + fanCurve(Q) - 0.5 |U_face|^2 on an inflow face (and without the dynamic term on a backflow face).
    The constructor (fanPressure.C L33-52) reads `fanCurve` (Function1<scalar>, x in m3/s, value in the units of p), `direction` (in | out); it inherits `p0` (required),
    `value` (optional, else p0), `U` (default U), `phi` (default phi), `rho` (default rho), `psi` (default none), `gamma` (default 1) from totalPressure / dynamicPressure
    (totalPressureFvPatchScalarField.C L33-44, dynamicPressureFvPatchScalarField.C L96-114). Every keyword is written below, the optional ones with their defaults.
  * Polynomial1.C: a polynomial Function1 is `polynomial (a0 a1 ...)`, a FLAT list in INCREASING power (value(x) = a0 + a1 x + ...). The pair form ((c e) (c e)) of older
    releases is not read by OpenFOAM-13.
  * magSqr (functionObjects/field/magSqr/magSqr.H, fieldExpression.C L33-47): `type magSqr; field U; result <name>;` registers the volScalarField <name> = magSqr(U), boundary
    values included; `writeControl none` (timeControl.C L36-44) keeps it out of the time directories. surfaceFieldValue then averages it over the inlet patch like p.
  * pitzDailySteady (tutorials/incompressibleFluid): `solver incompressibleFluid;` in controlDict, `ddtSchemes steadyState`, a `SIMPLE` block with `consistent yes` and
    `residualControl`, `relaxationFactors { equations { U 0.9; ".*" 0.9; } }`.
"""
from __future__ import annotations

import re

ROLES = ("steady", "gate", "lt")
CHILD_KEYS = ("mm_role", "mm_seed_child", "steady")              # the child keys only a y_mm child may carry
MOMENTUM_SCHEME = "bounded Gauss limitedLinearV 1"
SCHEME_NAMES = ("div(phi,U)", "div(phiFluidFlux,U)")             # the two momentum divergence schemes of the clot solver (the first is read only by an fvc diagnostic, .C L17587)
FO_NAMES = ("magSqrU", "inletU2")                                # the magSqr(U) helper and the inlet areaAverage that reads it (G4); inletFlux and inletP already exist
FLOAT = r"[-+0-9.eE]+"


# ---- the resistive inlet ---------------------------------------------------------------------------------------------------------------------------------------------
def fan_entry(p_m2_s2: float, r_fan: float) -> str:
    """the one-line boundaryField entry of the p inlet: every keyword fanPressure / totalPressure / dynamicPressure reads (module docstring)"""
    return (f"    inlet {{ type fanPressure; fanCurve polynomial ({p_m2_s2!r} {-r_fan!r}); direction in; p0 uniform 0; value uniform {p_m2_s2!r}; "
            f"U U; phi phi; rho rho; psi none; gamma 1; }}")


def fan_parse(body: str) -> dict:
    """-> {'p0', 'value', 'a0', 'a1', 'direction', 'U', 'phi', 'rho', 'psi', 'gamma'} of the inlet entry of a written boundaryField body; raises ValueError on any other form"""
    m = re.search(r"\binlet\s*\{([^}]*)\}", body)
    if not m:
        raise ValueError("no inlet block")
    blk = m.group(1)

    def one(key: str, pat: str = r"[^;\s]+"):
        mm = re.search(rf"\b{key}\s+({pat})\s*;", blk)
        if not mm:
            raise ValueError(f"the inlet block lacks `{key}`")
        return mm.group(1)
    if one("type") != "fanPressure":
        raise ValueError(f"the inlet type is {one('type')!r}, not fanPressure")
    cm = re.search(rf"\bfanCurve\s+polynomial\s*\(\s*({FLOAT})\s+({FLOAT})\s*\)\s*;", blk)
    if not cm:
        raise ValueError("fanCurve is not `polynomial (a0 a1)` (OpenFOAM-13's flat increasing-power list of two coefficients)")
    out = {"a0": float(cm.group(1)), "a1": float(cm.group(2)), "direction": one("direction"), "U": one("U"), "phi": one("phi"), "rho": one("rho"), "psi": one("psi"),
           "gamma": float(one("gamma", FLOAT))}
    for k in ("p0", "value"):
        mm = re.search(rf"\b{k}\s+uniform\s+({FLOAT})\s*;", blk)
        if not mm:
            raise ValueError(f"the inlet block lacks `{k} uniform <number>`")
        out[k] = float(mm.group(1))
    return out


def fan_check(parsed: dict, p_m2_s2: float, r_fan: float) -> None:
    """the written entry against the derived P and R (exact floats: repr round-trips) and the keywords against their intended values"""
    want = {"p0": 0.0, "value": p_m2_s2, "a0": p_m2_s2, "a1": -r_fan, "direction": "in", "U": "U", "phi": "phi", "rho": "rho", "psi": "none", "gamma": 1.0}
    bad = {k: (parsed.get(k), v) for k, v in want.items() if parsed.get(k) != v}
    if bad:
        raise ValueError(f"the fanPressure inlet reads back {bad} (got, wanted)")


# ---- the momentum scheme ---------------------------------------------------------------------------------------------------------------------------------------------
def apply_schemes(text: str) -> str:
    """fvSchemes with the two momentum divergence schemes on limitedLinearV (each line exactly once; anything else is refused)"""
    for name in SCHEME_NAMES:
        pat = re.compile(rf"(?m)^(\s*{re.escape(name)}\s+)bounded Gauss upwind;")
        text, n = pat.subn(lambda m: m.group(1) + MOMENTUM_SCHEME + ";", text)
        if n != 1:
            raise ValueError(f"fvSchemes: `{name} bounded Gauss upwind;` found {n} times (it must be there exactly once to be replaced)")
    return text


def read_schemes(text: str) -> dict:
    body = re.sub(r"//[^\n]*", "", text)
    return {n: (re.search(rf"(?m)^\s*{re.escape(n)}\s+([^;]+);", body).group(1).strip() if re.search(rf"(?m)^\s*{re.escape(n)}\s+([^;]+);", body) else None) for n in SCHEME_NAMES}


def schemes_check(text: str) -> None:
    got = read_schemes(text)
    if any(v != MOMENTUM_SCHEME for v in got.values()):
        raise ValueError(f"fvSchemes momentum schemes read back {got}, not {MOMENTUM_SCHEME!r}")


# ---- the function objects G4 reads -----------------------------------------------------------------------------------------------------------------------------------
def function_objects() -> str:
    """magSqrU (execute every step, never written) and inletU2 (areaAverage(magSqrU) on the inlet, every step): with inletFlux (orientedSum(phi)) and inletP (areaAverage(p)),
    already in every wide child, they are the three stock instruments of the BC identity area-mean(p + 0.5 |U|^2) = P - R Q."""
    return ("    magSqrU\n    {\n"
            "        type            magSqr;\n"
            "        libs            (\"libfieldFunctionObjects.so\");\n"
            "        field           U;\n"
            "        result          magSqrU;\n"
            "        executeControl  timeStep;\n"
            "        executeInterval 1;\n"
            "        writeControl    none;\n"
            "    }\n"
            "    inletU2\n    {\n"
            "        type            surfaceFieldValue;\n"
            "        libs            (\"libfieldFunctionObjects.so\");\n"
            "        writeControl    timeStep;\n"
            "        writeInterval   1;\n"
            "        writeFields     no;\n"
            "        patch           inlet;\n"
            "        operation       areaAverage;\n"
            "        fields          (magSqrU);\n"
            "    }\n")


def function_objects_check(blocks: dict) -> None:
    """blocks: {name: body} of the controlDict's function objects (create_cases.controldict_function_blocks)"""
    for name in FO_NAMES:
        if name not in blocks:
            raise ValueError(f"the controlDict lacks the function object {name}")
    m, u = blocks["magSqrU"], blocks["inletU2"]
    want_m = {"type": "magSqr", "field": "U", "result": "magSqrU", "executeControl": "timeStep", "executeInterval": "1", "writeControl": "none"}
    for k, v in want_m.items():
        mm = re.search(rf"\b{k}\s+([^;\s]+)\s*;", m)
        if not mm or mm.group(1) != v:
            raise ValueError(f"magSqrU: {k} reads back {mm.group(1) if mm else None!r}, not {v!r}")
    want_u = {"type": "surfaceFieldValue", "writeControl": "timeStep", "writeInterval": "1", "writeFields": "no", "patch": "inlet", "operation": "areaAverage"}
    for k, v in want_u.items():
        mm = re.search(rf"\b{k}\s+([^;\s]+)\s*;", u)
        if not mm or mm.group(1) != v:
            raise ValueError(f"inletU2: {k} reads back {mm.group(1) if mm else None!r}, not {v!r}")
    if not re.search(r"\bfields\s*\(\s*magSqrU\s*\)\s*;", u):
        raise ValueError("inletU2: fields is not (magSqrU)")


# ---- the stock steady case MM_STEADY ---------------------------------------------------------------------------------------------------------------------------------
STEADY_KEYS = ("iteration_cap", "write_every_iterations", "purge_write", "relax_U", "residual_control", "n_non_orthogonal_correctors", "wall_budget_h")


def steady_controldict(steady: dict, functions_body: str, wall_budget_s: int) -> str:
    return ("FoamFile\n{\n    format ascii;\n    class dictionary;\n    object controlDict;\n}\n\n"
            "application foamRun;\nsolver incompressibleFluid;\n\n"
            "startFrom startTime;\nstartTime 0;\nstopAt endTime;\n"
            f"endTime {int(steady['iteration_cap'])};\ndeltaT 1;\n"
            f"writeControl timeStep;\nwriteInterval {int(steady['write_every_iterations'])};\npurgeWrite {int(steady['purge_write'])};\n"
            "writeFormat ascii;\nwritePrecision 17;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 10;\nrunTimeModifiable false;\n\n"
            "functions\n{\n"
            "    wallBudget\n    {\n"
            "        type            stopAtClockTime;\n"
            "        libs            (\"libutilityFunctionObjects.so\");\n"
            f"        stopTime        {int(wall_budget_s)};\n"
            "        action          writeNow;\n"
            "    }\n" + functions_body + "}\n")


def steady_fvschemes() -> str:
    return ("FoamFile\n{\n    format ascii;\n    class dictionary;\n    object fvSchemes;\n}\n\n"
            "ddtSchemes\n{\n    default steadyState;\n}\n\n"
            "gradSchemes\n{\n    default Gauss linear;\n}\n\n"
            "divSchemes\n{\n    default none;\n"
            f"    div(phi,U) {MOMENTUM_SCHEME};\n"
            "    div((nuEff*dev2(T(grad(U))))) Gauss linear;\n}\n\n"
            "laplacianSchemes\n{\n    default Gauss linear corrected;\n}\n\n"
            "interpolationSchemes\n{\n    default linear;\n}\n\n"
            "snGradSchemes\n{\n    default corrected;\n}\n")


def steady_fvsolution(steady: dict) -> str:
    rc = steady["residual_control"]
    return ("FoamFile\n{\n    format ascii;\n    class dictionary;\n    object fvSolution;\n}\n\n"
            "solvers\n{\n"
            "    p { solver GAMG; tolerance 1e-12; relTol 0.01; smoother GaussSeidel; }\n"
            "    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0.1; }\n}\n\n"
            "SIMPLE\n{\n"
            f"    nNonOrthogonalCorrectors {int(steady['n_non_orthogonal_correctors'])};\n"
            "    consistent yes;\n"
            f"    residualControl {{ p {rc!r}; U {rc!r}; }}\n}}\n\n"
            f"relaxationFactors\n{{\n    equations\n    {{\n        U {steady['relax_U']!r};\n        \".*\" {steady['relax_U']!r};\n    }}\n}}\n")


def steady_physical_properties(nu_m2_s: float) -> str:
    return ("FoamFile\n{\n    format ascii;\n    class dictionary;\n    location \"constant\";\n    object physicalProperties;\n}\n"
            f"viscosityModel constant;\nnu [0 2 -1 0 0 0 0] {nu_m2_s!r};\n")


def steady_momentum_transport() -> str:
    return "FoamFile\n{\n    format ascii;\n    class dictionary;\n    location \"constant\";\n    object momentumTransport;\n}\nsimulationType laminar;\n"


def steady_check(files: dict, steady: dict, nu_m2_s: float) -> None:
    """files: {'controlDict', 'fvSchemes', 'fvSolution', 'physicalProperties', 'momentumTransport'} texts read back from the WRITTEN case; every value against the child's keys"""
    c = re.sub(r"//[^\n]*", "", files["controlDict"])
    top = c.split("functions", 1)[0]
    for key, want in (("application", "foamRun"), ("solver", "incompressibleFluid"), ("startFrom", "startTime"), ("startTime", "0"), ("stopAt", "endTime"),
                      ("endTime", str(int(steady["iteration_cap"]))), ("deltaT", "1"), ("writeControl", "timeStep"), ("writeInterval", str(int(steady["write_every_iterations"]))),
                      ("purgeWrite", str(int(steady["purge_write"]))), ("writePrecision", "17")):
        m = re.search(rf"(?m)^\s*{key}\s+([^;\s]+)\s*;", top)
        if not m or m.group(1) != want:
            raise ValueError(f"MM_STEADY controlDict {key} reads back {m.group(1) if m else None!r}, not {want!r}")
    if re.search(r"adjustTimeStep|adjustableRunTime|setTimeStep|libs\s*\(\s*\"libphaseClot", top):
        raise ValueError("MM_STEADY controlDict carries a clot-solver or time-step-adjusting entry")
    s = re.sub(r"//[^\n]*", "", files["fvSchemes"])
    if not re.search(r"ddtSchemes\s*\{\s*default\s+steadyState\s*;", s):
        raise ValueError("MM_STEADY fvSchemes: ddtSchemes default is not steadyState")
    m = re.search(rf"(?m)^\s*div\(phi,U\)\s+([^;]+);", s)
    if not m or m.group(1).strip() != MOMENTUM_SCHEME:
        raise ValueError(f"MM_STEADY fvSchemes: div(phi,U) reads back {m.group(1).strip() if m else None!r}, not {MOMENTUM_SCHEME!r}")
    v = re.sub(r"//[^\n]*", "", files["fvSolution"])
    for pat, what in ((r"\bSIMPLE\s*\{", "a SIMPLE block"), (r"consistent\s+yes\s*;", "consistent yes"),
                      (rf"nNonOrthogonalCorrectors\s+{int(steady['n_non_orthogonal_correctors'])}\s*;", "nNonOrthogonalCorrectors"),
                      (rf"residualControl\s*\{{\s*p\s+{re.escape(repr(steady['residual_control']))}\s*;\s*U\s+{re.escape(repr(steady['residual_control']))}\s*;\s*\}}", "residualControl"),
                      (rf"\bU\s+{re.escape(repr(steady['relax_U']))}\s*;", "the U relaxation factor")):
        if not re.search(pat, v):
            raise ValueError(f"MM_STEADY fvSolution lacks {what}")
    pp = re.search(r"nu\s+\[0 2 -1 0 0 0 0\]\s+([-+0-9.eE]+)\s*;", files["physicalProperties"])
    if not pp or float(pp.group(1)) != nu_m2_s:
        raise ValueError(f"MM_STEADY physicalProperties nu reads back {pp.group(1) if pp else None!r}, not {nu_m2_s!r}")
    if not re.search(r"simulationType\s+laminar\s*;", files["momentumTransport"]):
        raise ValueError("MM_STEADY momentumTransport is not laminar")
