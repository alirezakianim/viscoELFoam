#!/usr/bin/env python3
"""The cold start of a Y_MM child from another child's last state (design research/designs/2026-11-09-case-y-mm-clot.md Amendment 2.1 #5).

    y_mm_start.py <case dir> [--source DIR]       Allrun runs it after the initialiser and before foamRun, for a child whose child.json names `mm_seed_child`
    y_mm_start.py --self-test                     the copy on synthetic cases and every refusal, each shown failing (stdlib only; exit 0)

WHAT IT DOES (the child starts at time 0 on the SAME mesh, so nothing is interpolated):
  * the SOURCE is DIR/<mm_seed_child>/ (default <case>/../<mm_seed_child>, i.e. runs/; the runner's --seed-from stages an earlier session's tarball there). Its state is its LAST
    numeric time directory > 0: for MCA_STEADY (stock steady solver) that directory must hold U and p, closed by OpenFOAM's footer; for MCA_GATE (the clot solver) it is restart_driver.choose's
    latest FULL INTACT write (w, U, p, phiSkel, uniform/time, every file closed). There is NO fallback to an earlier directory: a source whose last directory is not usable is refused.
  * U and p: the source's `internalField nonuniform List<..> N (...)` statement is copied into the case's 0/U and 0/p EXACTLY (the source's own 17-digit tokens, not re-formatted), after
    asserting N == nCells and that the two `dimensions` lines are equal. The case's boundaryField (the fanPressure inlet) is untouched.
  * role `lt` only: 0/Vs is written with Vs = (v_bar, 0, 0) in the clot cells (c < 0, the population y_initialise.py counts as solid; the count is asserted equal to its summary.json
    solid_cells) and 0, zeroGradient on the open patches, empty front and back (the solver's Vs patch types, phaseClotAxisymmetricFluid.C L786-L810). An embolus arriving with the bulk flow
    (design section 3); the implicit drag slaves the in-clot fluid to it in the first step.
  * postProcessing/mmStart.json records the source, its time directory, the copied sizes and the steady log's convergence line (if any), and the sha256 of the copied statements.
The solver's phi is NOT copied: it is rebuilt from the copied U at the start (the verifier must show that and that step 1's mass balance matches the gate's last step: Amendment 2.1 #5).

  * AMENDMENT 3.1 C4 (docket research/investigations/20261110-1700-20261110-mm-steady-diverged/): a gate is seeded from a STEADY child only if that child's run-exit-code.txt is 0 AND y_mm_gates.assess_dir(seed, "steady")
    is PASS (G1: p_in > 0, and residuals converged below 1e-6, or on a plateau below 1e-4 with p_in and the daughter split settled; D3). A steady that exited 136 (the diverged launch 1) or that stopped at its iteration cap or wall budget with exit 0 and residuals of 0.1 is
    refused, exit 2: Allrun records it as a setup failure and MCA_GATE is NOT solved. The convergence line is still recorded in mmStart.json, with the exit code and the G1 numbers.

  * OI-108 (design 2026-11-12-case-y-mcu-unequal-daughters.md section 5 item 5): an lt child is seeded from a GATE only if the gate's run-exit-code.txt is 0 (gate_seed_check); a gate that
    exited non-zero (136: a crash after its last intact full write) or whose exit file is absent is refused, exit 2. The extraction from a tarball carries the gate's run-exit-code.txt.

EXIT: 0 ok; 2 the source state is missing or unusable (or the steady seed is not a converged run); 3 a size, dimension or count mismatch; 4 bad input.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import sys
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
import restart_driver as rd  # noqa: E402  (scripts/restart_driver.py: choose / classify / FOOTER)
import y_mm_gates  # noqa: E402  (stdlib only: assess_dir(seed, "steady") is the seed's G1)

SOLVER_LOGS = ("log.foamRun", "log.phaseClotAxisymmetricFluid")   # the steady (stock) child logs to the first, every other child to the second
FIELDS = (("U", "vector"), ("p", "scalar"))
STEADY_SERIES = ("inletFlux", "outletFlux1", "inletP", "outletP")     # the function-object tables assess_dir(seed, "steady") reads (G1: p_in, the split q_d1/q_in; dP_dom)
STATEMENT = re.compile(r"internalField\s+nonuniform\s+List<(\w+)>\s+(\d+)\s*\(")


class StartError(Exception):
    def __init__(self, code: int, message: str):
        super().__init__(message)
        self.code = code


def closed(path: Path) -> bool:
    """A non-empty file whose last non-blank line is OpenFOAM's footer."""
    if not path.is_file() or path.stat().st_size == 0:
        return False
    with open(path, "rb") as fh:
        fh.seek(max(0, path.stat().st_size - 256))
        tail = [ln for ln in fh.read().splitlines() if ln.strip()]
    return bool(tail) and bool(rd.FOOTER.match(tail[-1]))


def statement(text: str, who: str) -> tuple:
    """(kind, n, the whole `internalField nonuniform List<kind> n ( ... )\\n;` text) of a field file; a uniform field or a malformed list is refused."""
    m = STATEMENT.search(text)
    if not m:
        raise StartError(2, f"{who}: internalField is not `nonuniform List<..> N (...)` (a uniform field is not a solved state)")
    depth, i = 1, m.end()
    while depth and i < len(text):
        depth += {"(": 1, ")": -1}.get(text[i], 0)
        i += 1
    if depth:
        raise StartError(2, f"{who}: the internalField list is not closed")
    j = text.index(";", i)
    if text[i:j].strip():
        raise StartError(2, f"{who}: text between the internalField list and its `;`: {text[i:j].strip()[:40]!r}")
    return m.group(1), int(m.group(2)), text[m.start():j + 1]


def dimensions(text: str) -> str:
    m = re.search(r"(?m)^\s*dimensions\s+(\[[^\]]*\])\s*;", text)
    return m.group(1) if m else ""


def pick_source(src: Path, role: str) -> Path:
    """The source's state directory (module docstring); StartError(2) when there is none."""
    if not src.is_dir():
        raise StartError(2, f"the seed child's directory {src} does not exist")
    dirs = rd.time_dirs(src)
    if not dirs:
        raise StartError(2, f"{src} holds no time directory > 0: nothing to start from")
    if role == "gate":
        try:
            return rd.choose(src)[0]
        except rd.RestartError as error:
            raise StartError(2, str(error)) from error
    last = dirs[-1]
    for f in ("U", "p"):
        if not closed(last / f):
            raise StartError(2, f"the last time directory {last} has no intact {f} (absent, empty or cut off): there is no fallback to an earlier one")
    return last


def steady_seed_check(seed_dir: Path) -> dict:
    """Amendment 3.1 C4: the steady seed's run-exit-code.txt is 0 AND y_mm_gates.assess_dir(seed, "steady") is PASS, else StartError(2). -> {"exit_code": 0, "g1": the G1 numbers}."""
    code = seed_dir / "run-exit-code.txt"
    if not code.is_file():
        raise StartError(2, f"the seed child's {code} is absent: a steady state that was not seen to finish is not a start")
    text = code.read_text().strip()
    if text != "0":
        raise StartError(2, f"the seed child exited with code {text!r}, not 0: its fields are not a solved state (docket 20261110-1700, C4)")
    try:
        res = y_mm_gates.assess_dir(seed_dir, "steady")
    except (OSError, ValueError, KeyError, y_mm_gates.Refused) as error:
        raise StartError(2, f"the seed child's G1 could not be scored ({type(error).__name__}: {error}): its postProcessing tables or log are absent or unreadable") from error
    g1 = res["gates"]["G1"]
    if res["verdict"] != y_mm_gates.PASS:
        raise StartError(2, f"the seed child exited 0 but its G1 is {res['verdict']}: {g1.get('why')} (a steady that has not converged is not a start; docket 20261110-1700, C4)")
    return {"exit_code": 0, "g1": {k: g1[k] for k in ("verdict", "p_in_last", "dp_rel_100", "spread_rel_100", "split_spread_rel_100", "res_last", "res_plateau_max") if k in g1}}


def gate_seed_check(seed_dir: Path) -> dict:
    """OI-108: the gate seed's run-exit-code.txt is 0, else StartError(2) (an intact last full write of a run that then crashed is not a finished gate). -> {"exit_code": 0}."""
    code = seed_dir / "run-exit-code.txt"
    if not code.is_file():
        raise StartError(2, f"the gate seed's {code} is absent: a gate that was not seen to finish is not a start (OI-108)")
    text = code.read_text().strip()
    if text != "0":
        raise StartError(2, f"the gate seed exited with code {text!r}, not 0: its last full write is not a finished gate (OI-108)")
    return {"exit_code": 0}


def needed_seeds(selected: list, controls: Path) -> dict:
    """{seed child: the role it has} for the SELECTED children (ids) whose mm_seed_child is not itself selected: that state must come from an earlier session (the runner's --seed-from).
    The seed of a gate is the steady child, the seed of an lt is the gate. Pure controls reading."""
    kids = {c["child_id"]: c for c in json.loads(controls.read_text())["children"]}
    out = {}
    for cid in selected:
        seed = kids.get(cid, {}).get("mm_seed_child")
        if seed is None or seed in selected:
            continue
        out[seed] = "steady" if kids[cid].get("mm_role") == "gate" else "gate"
    return out


def extract_from_tarball(tarball: Path, child: str, role: str, dest: Path) -> dict:
    """Extract from an earlier session's case-after-run tarball the state `start` will copy: runs/<child>/<time dir> (role steady: the LAST numeric directory, which must hold U and p, with no
    fallback; role gate: the greatest directory that is a full write: w, U, p, phiSkel, uniform/time) and the child's log, into dest/<child>/. Two passes (the first reads names only); every member
    is written to an explicit path inside dest, one at a time."""
    pat = re.compile(r"^[^/]+/runs/([^/]+)/(.+)$")
    names: dict = {}
    with tarfile.open(tarball, "r:*") as tf:
        for m in tf:
            hit = pat.match(m.name)
            if m.isfile() and hit and hit.group(1) == child:
                parts = hit.group(2).split("/")
                try:
                    if len(parts) >= 2 and float(parts[0]) > 0:
                        names.setdefault(parts[0], set()).add("/".join(parts[1:]))
                except ValueError:
                    continue
    need = {"steady": {"U", "p"}, "gate": {"w", "U", "p", "phiSkel", "uniform/time"}}[role]
    if not names:
        raise StartError(2, f"{tarball} holds no time directory > 0 of {child}")
    if role == "steady":
        pick = max(names, key=float)
        if not need <= names[pick]:
            raise StartError(2, f"{tarball}: the last time directory of {child} ({pick}) lacks {sorted(need - names[pick])}: there is no fallback to an earlier one")
    else:
        full = [d for d, have in names.items() if need <= have]
        if not full:
            raise StartError(2, f"{tarball} holds no full write (a directory with {', '.join(sorted(need))}) of {child}")
        pick = max(full, key=float)
    n = 0
    dest = dest.resolve()
    with tarfile.open(tarball, "r:*") as tf:
        for m in tf:
            hit = pat.match(m.name)
            if not (m.isfile() and hit and hit.group(1) == child):
                continue
            rel = hit.group(2)
            parts_ = rel.split("/")
            seed_state = rel == "run-exit-code.txt" or (role == "steady" and parts_[0] == "postProcessing" and len(parts_) > 2 and parts_[1] in STEADY_SERIES)   # C4 / OI-108: what the seed checks read
            if parts_[0] != pick and rel not in SOLVER_LOGS and not seed_state:
                continue
            out = (dest / child / rel).resolve()
            if dest not in out.parents:
                raise StartError(4, f"archive member {m.name} would leave {dest}")
            out.parent.mkdir(parents=True, exist_ok=True)
            with tf.extractfile(m) as src, open(out, "wb") as dst:
                shutil.copyfileobj(src, dst)
            n += 1
    return {"tarball": str(tarball), "child": child, "role": role, "time_dir": pick, "members_extracted": n}


def start(case: Path, source_root: Path) -> dict:
    spec = json.loads((case / "child.json").read_text())
    role, seed = spec.get("mm_role"), spec.get("mm_seed_child")
    if role not in ("gate", "lt") or not isinstance(seed, str) or not seed or "/" in seed:
        raise StartError(4, f"child.json: mm_role {role!r} / mm_seed_child {seed!r}: only a gate or lt child is seeded")
    # the source's role: the gate is seeded from the steady child (stock directories), the lt from the gate (the clot solver's full writes)
    src_dir = pick_source(source_root / seed, "steady" if role == "gate" else "gate")
    seed_check = steady_seed_check(source_root / seed) if role == "gate" else gate_seed_check(source_root / seed)        # C4 (a steady seed: exit 0 and G1) / OI-108 (a gate seed: exit 0)
    n = int(json.loads((case / "constant" / "yGate.json").read_text())["mesh"]["counts"]["nCells"])
    out = {"child": spec["child_id"], "role": role, "seed_child": seed, "source_dir": str(src_dir), "source_time": src_dir.name, "nCells": n, "fields": {}, "seed_check": seed_check}
    new = {}
    for name, kind in FIELDS:
        s_text = (src_dir / name).read_text()
        t_path = case / "0" / name
        t_text = t_path.read_text()
        k, cnt, stmt = statement(s_text, f"{src_dir / name}")
        if k != kind or cnt != n:
            raise StartError(3, f"{src_dir / name}: List<{k}> {cnt}, the case needs List<{kind}> {n}")
        if dimensions(s_text) != dimensions(t_text) or not dimensions(t_text):
            raise StartError(3, f"{name}: the source's dimensions {dimensions(s_text)!r} differ from the case's {dimensions(t_text)!r}")
        pat = re.compile(r"internalField\s+(?:uniform\s+[^;]+|nonuniform\s+List<\w+>\s+\d+\s*\(.*?\))\s*;", re.S)
        if len(pat.findall(t_text)) != 1:
            raise StartError(4, f"{t_path}: cannot find its single internalField statement")
        new[t_path] = pat.sub(lambda _m: stmt, t_text, count=1)
        out["fields"][name] = {"kind": kind, "count": cnt, "sha256": hashlib.sha256(stmt.encode()).hexdigest()}
    if role == "lt":
        c_text = (case / "0" / "c").read_text()
        ck, cc, c_stmt = statement(c_text, "0/c")
        if ck != "scalar" or cc != n:
            raise StartError(3, f"0/c: List<{ck}> {cc}, the case needs List<scalar> {n}")
        c = [float(v) for v in re.findall(r"(?m)^\s*([-+0-9.eE]+)\s*$", c_stmt[c_stmt.index("(") + 1:c_stmt.rindex(")")])]
        if len(c) != n:
            raise StartError(3, f"0/c: parsed {len(c)} values, the case has {n} cells")
        solid = sum(1 for v in c if v < 0.0)
        summ = json.loads((case / "postProcessing" / "initialisation" / "summary.json").read_text())
        if summ["solid_cells"] != solid or solid == 0:
            raise StartError(3, f"0/c has {solid} cells with c < 0, the initialiser's summary says {summ['solid_cells']} (and a clot child needs at least one)")
        vbar = float(spec["mm"]["v_bar_sim_m_s"])
        body = "\n".join(f"({vbar:.17g} 0 0)" if v < 0.0 else "(0 0 0)" for v in c)
        vs = ("FoamFile\n{\n    format ascii;\n    class volVectorField;\n    location \"0\";\n    object Vs;\n}\n"
              "dimensions [0 1 -1 0 0 0 0];\n"
              f"internalField nonuniform List<vector>\n{n}\n(\n{body}\n)\n;\n"
              "boundaryField\n{\n    inlet { type zeroGradient; }\n    outlet { type zeroGradient; }\n    wall { type zeroGradient; }\n    front { type empty; }\n    back { type empty; }\n}\n")
        new[case / "0" / "Vs"] = vs
        out["Vs"] = {"v_bar_sim_m_s": vbar, "direction": [1, 0, 0], "clot_cells_c_lt_0": solid}
    for path, text in new.items():
        path.write_text(text)
    log = next((p for n in SOLVER_LOGS if (p := source_root / seed / n).is_file()), None)
    if log is not None:
        lines = [ln for ln in log.read_text(errors="replace").splitlines() if "solution converged" in ln]
        out["source_convergence_line"] = lines[-1] if lines else None
    pp = case / "postProcessing"
    pp.mkdir(exist_ok=True)
    (pp / "mmStart.json").write_text(json.dumps(out, indent=2) + "\n")
    return out


def main(argv: list) -> int:
    if argv and argv[0] == "--self-test":
        self_test()
        print("y_mm_start self-test ok")
        return 0
    if not argv:
        print(__doc__)
        return 4
    case = Path(argv[0]).resolve()
    source = case.parent
    if "--source" in argv:
        source = Path(argv[argv.index("--source") + 1]).resolve()
    try:
        out = start(case, source)
    except StartError as error:
        print(f"y_mm_start.py: {error}")
        return error.code
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as error:
        print(f"y_mm_start.py: {type(error).__name__}: {error}")
        return 4
    print(json.dumps(out, indent=2))
    return 0


# ---- the self-test: synthetic cases, the copy, and every refusal shown failing -------------------------------------------------------------------------------------------------
FOOT = "\n// ************************************************************************* //\n"


def _field(cls: str, name: str, dims: str, kind: str, values, boundary: str = "inlet { type zeroGradient; }", closed_: bool = True, uniform: bool = False) -> str:
    body = "\n".join(values)
    internal = "internalField uniform 0;" if uniform else f"internalField nonuniform List<{kind}>\n{len(values)}\n(\n{body}\n)\n;"
    t = f"FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {name};\n}}\ndimensions {dims};\n{internal}\nboundaryField\n{{\n    {boundary}\n}}\n"
    return t + (FOOT if closed_ else "")


def _steady_seed_state(seed_root: Path, exit_code: str = "0", res: float = 1e-8, p_slope: float = 0.0, split_slope: float = 0.0, tables: bool = True) -> None:
    """The steady seed's evidence (C4) in seed_root (= <source>/MCA_STEADY): run-exit-code.txt, log.foamRun with 150 iterations of initial residual `res`, and the four function-object tables (inletFlux,
    outletFlux1, inletP, outletP) of 150 rows; p_in and the split q_d1/q_in drift by p_slope / split_slope per iteration (0 = settled)."""
    seed_root.mkdir(parents=True, exist_ok=True)
    if exit_code is not None:
        (seed_root / "run-exit-code.txt").write_text(f"{exit_code}\n")
    its = range(1, 151)
    (seed_root / "log.foamRun").write_text("".join(
        f"Time = {k}\n\nsmoothSolver:  Solving for Ux, Initial residual = {res!r}, Final residual = 1e-9, No Iterations 1\nsmoothSolver:  Solving for Uy, Initial residual = {res!r}, Final residual = 1e-9, No Iterations 1\n"
        f"GAMG:  Solving for p, Initial residual = {res!r}, Final residual = 1e-9, No Iterations 1\n\n" for k in its) + "End\n")
    if tables:
        for name, f in (("inletFlux", lambda k: -5.857e-13), ("outletFlux1", lambda k: 0.5 * 5.857e-13 * (1 + split_slope * k)), ("inletP", lambda k: 8.6e-5 * (1 + p_slope * k)), ("outletP", lambda k: 0.0)):
            d = seed_root / "postProcessing" / name / "0"
            d.mkdir(parents=True, exist_ok=True)
            col = "areaAverage(p)" if name.endswith("P") else "orientedSum(phi)"
            (d / "surfaceFieldValue.dat").write_text(f"# Surface field value\n# Time\t{col}\n" + "".join(f"{float(k)!r}\t{f(k)!r}\n" for k in its))


def _make(root: Path, role: str, n: int = 4, mutate=None) -> tuple:
    """-> (case, source_root) for a gate (seeded from a steady dir) or an lt (seeded from a gate dir with a full write)."""
    case = root / "case"
    seed = "MCA_STEADY" if role == "gate" else "MCA_GATE"
    (case / "0").mkdir(parents=True)
    (case / "constant").mkdir()
    (case / "postProcessing" / "initialisation").mkdir(parents=True)
    spec = {"child_id": "MM_X", "mm_role": role, "mm_seed_child": seed, "mm": {"v_bar_sim_m_s": 0.01004}}
    (case / "child.json").write_text(json.dumps(spec))
    (case / "constant" / "yGate.json").write_text(json.dumps({"mesh": {"counts": {"nCells": n}}}))
    U0 = [f"({i}.5 0 0)" for i in range(n)]
    (case / "0" / "U").write_text(_field("volVectorField", "U", "[0 1 -1 0 0 0 0]", "vector", ["(0 0 0)"] * n))
    (case / "0" / "p").write_text(_field("volScalarField", "p", "[0 2 -2 0 0 0 0]", "scalar", ["0"] * n, "inlet { type fanPressure; }"))
    c = ["1", "-1", "-0.9999", "0.2"][:n]
    (case / "0" / "c").write_text(_field("volScalarField", "c", "[0 0 0 0 0 0 0]", "scalar", c))
    (case / "postProcessing" / "initialisation" / "summary.json").write_text(json.dumps({"solid_cells": sum(1 for v in c if float(v) < 0)}))
    src = root / "src" / seed / "12"
    src.mkdir(parents=True)
    (src / "U").write_text(_field("volVectorField", "U", "[0 1 -1 0 0 0 0]", "vector", [f"({i}.123456789012345678 0 0)" for i in range(n)]))
    (src / "p").write_text(_field("volScalarField", "p", "[0 2 -2 0 0 0 0]", "scalar", [f"{i}e-3" for i in range(n)]))
    if role == "gate":
        _steady_seed_state(root / "src" / seed)                         # a settled steady that exited 0 (C4): the seed the copy tests start from
    if role == "lt":
        (root / "src" / seed / "run-exit-code.txt").write_text("0\n")     # OI-108: the gate seed finished
        for f in ("w", "phiSkel"):
            (src / f).write_text(_field("volScalarField", f, "[0 0 0 0 0 0 0]", "scalar", ["1"] * n))
        (src / "uniform").mkdir()
        (src / "uniform" / "time").write_text("FoamFile\n{\n    format ascii;\n    class dictionary;\n    object time;\n}\nvalue 12;\nname \"12\";\nindex 7;\ndeltaT 1e-05;\n" + FOOT)
    if mutate:
        mutate(case, root / "src" / seed)
    return case, root / "src"


def self_test() -> None:
    def expect(label, role, code, why, mutate=None, n=4):
        with tempfile.TemporaryDirectory(prefix="ymmstart-") as tmp:
            case, srcroot = _make(Path(tmp), role, n, mutate)
            try:
                start(case, srcroot)
            except StartError as error:
                assert error.code == code and why in str(error), f"{label}: exit {error.code} / {error}, wanted {code} / {why!r}"
                print(f"negative refused: {label}: exit {error.code}: {str(error)[:110]}")
                return
            raise AssertionError(f"{label}: NOT refused")

    # the copy: exact tokens, and Vs for the lt
    for role in ("gate", "lt"):
        with tempfile.TemporaryDirectory(prefix="ymmstart-") as tmp:
            case, srcroot = _make(Path(tmp), role)
            out = start(case, srcroot)
            u = (case / "0" / "U").read_text()
            assert "(0.123456789012345678 0 0)" in u or "(0.123456789012345678" in u, u
            assert "(3.123456789012345678 0 0)" in u and "fanPressure" in (case / "0" / "p").read_text() and "3e-3" in (case / "0" / "p").read_text()
            assert (case / "postProcessing" / "mmStart.json").is_file() and out["source_time"] == "12"
            if role == "lt":
                vs = (case / "0" / "Vs").read_text()
                assert vs.count("(0.01004 0 0)") == 2 and vs.count("(0 0 0)") == 2 and "object Vs;" in vs, vs
            else:
                assert not (case / "0" / "Vs").exists()
    print("copy ok: U and p tokens exact, the fanPressure inlet untouched, Vs = v_bar in the 2 clot cells (lt only)")
    with tempfile.TemporaryDirectory(prefix="ymmstart-") as tmp:
        case, srcroot = _make(Path(tmp), "gate")
        rec = start(case, srcroot)
        assert rec["seed_check"]["exit_code"] == 0 and rec["seed_check"]["g1"]["verdict"] == "PASS", rec["seed_check"]
    print("seed check ok: a steady seed that exited 0 with G1 PASS is accepted, and mmStart.json records its exit code and G1 numbers")

    expect("no seed directory", "gate", 2, "does not exist", lambda c, s: shutil.rmtree(s))
    expect("no time directory > 0", "gate", 2, "no time directory", lambda c, s: shutil.rmtree(s / "12"))
    expect("the last directory lacks p", "gate", 2, "no intact p", lambda c, s: (s / "12" / "p").unlink())
    expect("the last directory lacks U", "gate", 2, "no intact U", lambda c, s: (s / "12" / "U").unlink())
    expect("U cut off (no footer)", "gate", 2, "no intact U", lambda c, s: (s / "12" / "U").write_text((s / "12" / "U").read_text().replace(FOOT, "\n")))
    expect("a later directory is empty: no fallback to the earlier one", "gate", 2, "no fallback", lambda c, s: ((s / "20").mkdir(), (s / "20" / "U").write_text(""), (s / "20" / "p").write_text("")))
    expect("U has the wrong cell count", "gate", 3, "the case needs", lambda c, s: (s / "12" / "U").write_text(_field("volVectorField", "U", "[0 1 -1 0 0 0 0]", "vector", ["(0 0 0)"] * 3)))
    expect("p in the wrong units (dynamic pressure)", "gate", 3, "dimensions", lambda c, s: (s / "12" / "p").write_text((s / "12" / "p").read_text().replace("[0 2 -2 0 0 0 0]", "[1 -1 -2 0 0 0 0]")))
    expect("a uniform source field (not a solved state)", "gate", 2, "not `nonuniform", lambda c, s: (s / "12" / "p").write_text(_field("volScalarField", "p", "[0 2 -2 0 0 0 0]", "scalar", [], uniform=True)))
    expect("lt: the gate's directory is a frame (no w, no uniform/time), not a full write", "lt", 2, "no full intact write", lambda c, s: (s / "12" / "w").unlink())
    expect("lt: the gate's uniform/time is missing", "lt", 2, "no full intact write", lambda c, s: (s / "12" / "uniform" / "time").unlink())
    expect("lt: the clot cell count disagrees with the initialiser's summary", "lt", 3, "initialiser's summary",
           lambda c, s: (c / "postProcessing" / "initialisation" / "summary.json").write_text(json.dumps({"solid_cells": 3})))
    expect("lt: no clot cell at all (c >= 0 everywhere)", "lt", 3, "at least one",
           lambda c, s: ((c / "0" / "c").write_text(_field("volScalarField", "c", "[0 0 0 0 0 0 0]", "scalar", ["1"] * 4)), (c / "postProcessing" / "initialisation" / "summary.json").write_text(json.dumps({"solid_cells": 0}))))

    # C4 (Amendment 3.1): the steady seed must have exited 0 AND be G1 PASS
    expect("C4: the steady seed exited 136 (the diverged launch 1)", "gate", 2, "exited with code '136'", lambda c, s: (s / "run-exit-code.txt").write_text("136\n"))
    expect("C4: the steady seed has no run-exit-code.txt", "gate", 2, "is absent", lambda c, s: (s / "run-exit-code.txt").unlink())
    expect("C4: the steady seed exited 0 at its cap with residuals of 0.1 (unconverged)", "gate", 2, "exited 0 but its G1 is FAIL", lambda c, s: _steady_seed_state(s, res=0.1))
    expect("C4: the steady seed exited 0 on a 5e-5 residual plateau, p_in still drifting 2e-5 per 100 iterations", "gate", 2, "p_in moves", lambda c, s: _steady_seed_state(s, p_slope=2e-7, res=5e-5))
    expect("C4: the steady seed exited 0, on a 5e-5 residual plateau, the daughter split drifting 1e-4 per 100 iterations", "gate", 2, "split q_d1/q_in spreads", lambda c, s: _steady_seed_state(s, res=5e-5, split_slope=1e-6))
    expect("C4: the steady seed exited 0 but has no postProcessing tables (G1 cannot be scored)", "gate", 2, "could not be scored", lambda c, s: shutil.rmtree(s / "postProcessing"))
    expect("C4: the steady seed exited 0 with only 50 iterations logged (INCOMPLETE is not PASS)", "gate", 2, "G1 is INCOMPLETE", lambda c, s: _steady_seed_state(s, res=1e-8) or (s / "log.foamRun").write_text("".join(f"Time = {k}\n\nGAMG:  Solving for p, Initial residual = 1e-8, Final residual = 1e-9, No Iterations 1\n\n" for k in range(1, 51)) + "End\n"))

    # OI-108: the lt's gate seed must have exited 0
    expect("OI-108: the gate seed exited 136 after an intact full write", "lt", 2, "exited with code '136'", lambda c, s: (s / "run-exit-code.txt").write_text("136\n"))
    expect("OI-108: the gate seed has no run-exit-code.txt", "lt", 2, "is absent", lambda c, s: (s / "run-exit-code.txt").unlink())

    def steady_role(c, s):
        sp = json.loads((c / "child.json").read_text())
        sp["mm_role"] = "steady"
        (c / "child.json").write_text(json.dumps(sp))
    expect("the steady child is not seeded", "gate", 4, "only a gate or lt child is seeded", steady_role)

    # the tarball path: the latest FULL write is extracted (a later frame without w is not chosen), the steady child's last directory must hold U and p, and the member paths are checked
    def tar_of(root: Path, role: str, members: dict) -> Path:
        t = root / "case-after-run-x.tar.gz"
        with tarfile.open(t, "w:gz") as tf:
            for name, text in members.items():
                f = root / "stage" / name
                f.parent.mkdir(parents=True, exist_ok=True)
                f.write_text(text)
                tf.add(f, arcname=f"case-after-run-x/runs/{name}")
        return t
    ufield = _field("volVectorField", "U", "[0 1 -1 0 0 0 0]", "vector", ["(1 0 0)"] * 4)
    pfield = _field("volScalarField", "p", "[0 2 -2 0 0 0 0]", "scalar", ["1"] * 4)
    sfield = _field("volScalarField", "w", "[0 0 0 0 0 0 0]", "scalar", ["1"] * 4)
    tfile = "FoamFile\n{\n    object time;\n}\nvalue 1;\nname \"1\";\nindex 3;\n" + FOOT
    with tempfile.TemporaryDirectory(prefix="ymmstart-tar-") as tmp:
        root = Path(tmp)
        full = {f"MCA_GATE/{d}/{f}": t for d in ("0.0116", "0.0058") for f, t in (("U", ufield), ("p", pfield), ("w", sfield), ("phiSkel", sfield), ("uniform/time", tfile))}
        full["MCA_GATE/0.012/U"] = ufield                     # a later FRAME: U only
        full["MCA_GATE/log.phaseClotAxisymmetricFluid"] = "x\n"
        full["MCA_GATE/log.foamRun"] = "x\n"
        full["MCA_GATE/run-exit-code.txt"] = "0\n"            # OI-108: carried with the seed
        rec = extract_from_tarball(tar_of(root, "gate", full), "MCA_GATE", "gate", root / "dest")
        assert (root / "dest" / "MCA_GATE" / "run-exit-code.txt").read_text() == "0\n", "the gate's run-exit-code.txt is not extracted with the seed (OI-108)"
        assert rec["time_dir"] == "0.0116" and (root / "dest" / "MCA_GATE" / "0.0116" / "uniform" / "time").is_file() and not (root / "dest" / "MCA_GATE" / "0.012").exists(), rec
        assert all((root / "dest" / "MCA_GATE" / n).is_file() for n in SOLVER_LOGS)
        print("tarball ok: the latest FULL write (0.0116) is extracted, the later frame (0.012) is not, the log is")
        for label, role, members, why in (
                ("tarball: the seed child is absent", "gate", {"OTHER/1/U": ufield}, "no time directory"),
                ("tarball: no full write of the gate (frames only)", "gate", {"MCA_GATE/1/U": ufield, "MCA_GATE/1/p": pfield}, "no full write"),
                ("tarball: the steady child's last directory lacks p", "steady", {"MCA_GATE/1/U": ufield, "MCA_GATE/1/p": pfield, "MCA_GATE/2/U": ufield}, "no fallback")):
            try:
                extract_from_tarball(tar_of(root, role, members), "MCA_GATE", role, root / "dest2")
            except StartError as error:
                assert error.code == 2 and why in str(error), (label, error)
                print(f"negative refused: {label}: exit {error.code}")
            else:
                raise AssertionError(f"{label}: NOT refused")
        # C4 through the tarball path: a steady seed's run-exit-code.txt and its four tables travel with the fields; the guard then reads the extracted copy
        def steady_tar(tag: str, **kw) -> Path:
            tr = root / f"tar-{tag}"
            _steady_seed_state(tr / "MCA_STEADY", **kw)
            mem = {"MCA_STEADY/12/U": ufield, "MCA_STEADY/12/p": pfield}
            for f in [x for x in (tr / "MCA_STEADY").rglob("*") if x.is_file()]:
                mem[f"MCA_STEADY/{f.relative_to(tr / 'MCA_STEADY')}"] = f.read_text()
            (root / f"tarroot-{tag}").mkdir()
            return tar_of(root / f"tarroot-{tag}", "steady", mem)
        for tag, kw, ok in (("good", {}, True), ("unconv", {"res": 0.1}, False)):
            rec = extract_from_tarball(steady_tar(tag, **kw), "MCA_STEADY", "steady", root / f"dest-{tag}")
            d = root / f"dest-{tag}" / "MCA_STEADY"
            assert (d / "run-exit-code.txt").is_file() and all((d / "postProcessing" / n / "0" / "surfaceFieldValue.dat").is_file() for n in STEADY_SERIES) and (d / "log.foamRun").is_file(), rec
            try:
                chk = steady_seed_check(d)
            except StartError as error:
                assert not ok and error.code == 2 and "exited 0 but its G1 is FAIL" in str(error), (tag, error)
                print(f"negative refused: tarball: an unconverged steady seed extracted with its evidence: exit {error.code}: {str(error)[:100]}")
            else:
                assert ok and chk["g1"]["verdict"] == "PASS", (tag, chk)
                print("tarball ok: a steady seed's run-exit-code.txt, tables and log are extracted with its fields and G1 PASS reads from the copy")
        # needed_seeds: the lt alone needs the gate from outside, the pair together needs nothing
        ctl = root / "controls.json"
        ctl.write_text(json.dumps({"children": [{"child_id": "S", "mm_role": "steady"}, {"child_id": "G", "mm_role": "gate", "mm_seed_child": "S"}, {"child_id": "L", "mm_role": "lt", "mm_seed_child": "G"}]}))
        assert needed_seeds(["L"], ctl) == {"G": "gate"} and needed_seeds(["S", "G"], ctl) == {} and needed_seeds(["G"], ctl) == {"S": "steady"} and needed_seeds(["S", "G", "L"], ctl) == {}
        print("needed_seeds ok: L alone needs G (gate); S + G needs nothing; G alone needs S (steady)")


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
