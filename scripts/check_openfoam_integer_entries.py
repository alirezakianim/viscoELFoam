#!/usr/bin/env python3
"""Every integer-typed OpenFOAM entry the main case's generator writes is an
INTEGER TOKEN in every child it generates.

Why: BATCH 86 launches 2-3 (docket research/investigations/
20261019-1345-20261019-b86-launch23-clockbudget) died at start-up with
"wrong token type - expected int64_t, found ... doubleScalar
34999.920000000013": controlDict functions/wallBudget/stopTime, which
OpenFOAM-13's stopAtClockTime reads as time_t. The value was present and
plausible; its TOKEN TYPE was wrong. OpenFOAM's tokenizer makes a number an
integer token only when every character after an optional leading '-' is a
digit (ISstream.C:291-313); "6.0", "1e3" and "34999.92" are doubleScalar
tokens, and operator>> for int32/int64/uint32 refuses them
(int32IO.C:55-63, int64IO.C:55-63, uint32IO.C:55-63).

What is checked, on the generator's whole matrix in a scratch copy (as
check_refused_dictionary_values.py does):
  system/controlDict  top level and every function object, by the rules in
                      CONTROLDICT_RULES / FUNCTION_RULES; a numeric entry no
                      rule classifies is itself a failure, so a new computed
                      entry cannot pass unread;
  system/fvSolution   PIMPLE/PISO/SIMPLE counters, *RefCell, every solver's
                      minIter/maxIter; unclassified numeric entries fail;
  system/blockMeshDict hex vertex labels, cell counts, edge end labels and
                      boundary face labels (blockMeshTools::read<label>);
  constant/phaseClotProperties every key the solver reads as an integer,
                      DERIVED from user-applications/phaseClotAxisymmetricFluid
                      (lookup*<label|int|...>("key") and label members
                      initialised from lookup("key")), not listed.
Each OpenFOAM-13 type source is cited to file:line in CITE; when the
OpenFOAM-13 source tree is present ($FOAM_SRC or
/Volumes/OpenFOAM-13/source/src) every cited line is re-read and must still
contain the cited text.

--self-test plants one mutation at a time (the real failed controlDict, a
fraction in each integer-typed class, an unclassified entry, a stale
citation) and requires each refused, a fractional scalar entry accepted and
the unmutated tree passing.
--generator/--controls run the guard on another generator (for example a
pre-fix backup) in the same scratch copy.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import generate_whole_matrix

ROOT = Path(__file__).resolve().parent.parent
CASE = ROOT / "cases" / "AM2020_planar_mural_detachment"
GATE = ROOT / "cases" / "AM2020_mural_geometry_gate"
CONTROLS = CASE / "constant" / "mainCaseControls.json"
SOLVER_DIR = ROOT / "user-applications" / "phaseClotAxisymmetricFluid"
# the real controlDict that killed B86 launches 2-3 (docket 20261019-1345-20261019-b86-launch23-clockbudget), kept
# under scripts/fixtures so the repo carries it: research/ is never published
FAILED_CONTROLDICT = ROOT / "scripts" / "fixtures" / "b86_W_35.controlDict.failed"
OF_SRC = Path(os.environ.get("FOAM_SRC") or "/Volumes/OpenFOAM-13/source/src")

# ISstream.C:291-313: a number token is a label only if every character after
# the first is a digit (the first may be '-'); otherwise readScalar.
INT_TOKEN = re.compile(r"-?[0-9]+\Z")
UINT_TOKEN = re.compile(r"[0-9]+\Z")
NUM_TOKEN = re.compile(r"[-+]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][-+]?[0-9]+)?\Z")
IDENT = re.compile(r"[A-Za-z_]\w*\Z")

# id: (path under OpenFOAM-13 src, line, text the line must contain)
CITE = {
    "token": ("OpenFOAM/db/IOstreams/Sstreams/ISstream.C", 313, "asLabel = isdigit(c);"),
    "int32": ("OpenFOAM/primitives/ints/int32/int32IO.C", 55, "if (t.isInteger32())"),
    "int64": ("OpenFOAM/primitives/ints/int64/int64IO.C", 55, "if (t.isInteger64())"),
    "uint32": ("OpenFOAM/primitives/ints/uint32/uint32IO.C", 55, "if (t.isUnsignedInteger32())"),
    "clock.decl": ("functionObjects/utilities/stopAt/stopAtClockTime/stopAtClockTime.H", 87,
                   "time_t stopTime_;"),
    "clock.read": ("functionObjects/utilities/stopAt/stopAtClockTime/stopAtClockTime.C", 83,
                   'dict.lookup("stopTime") >> stopTime_;'),
    "writePrecision": ("OpenFOAM/db/Time/TimeIO.C", 156, 'lookup<unsigned int>("writePrecision")'),
    "timePrecision.decl": ("OpenFOAM/db/Time/Time.H", 166, "static int precision_;"),
    "timePrecision": ("OpenFOAM/db/Time/TimeIO.C", 111, 'readIfPresent("timePrecision", precision_)'),
    "purgeWrite.decl": ("OpenFOAM/db/Time/Time.H", 141, "label  purgeWrite_;"),
    "purgeWrite": ("OpenFOAM/db/Time/TimeIO.C", 74, 'readIfPresent("purgeWrite", purgeWrite_)'),
    "writeInterval": ("OpenFOAM/db/Time/TimeIO.C", 55, "lookupBackwardsCompatible<scalar>"),
    "writeInterval.round": ("OpenFOAM/db/Time/Time.C", 1092, "writeInterval_ = label(writeInterval + 0.5);"),
    "startTime": ("OpenFOAM/db/Time/Time.C", 110, 'lookup<scalar>("startTime"'),
    "endTime": ("OpenFOAM/db/Time/TimeIO.C", 122, 'lookup<scalar>("endTime")'),
    "deltaT": ("OpenFOAM/db/Time/TimeIO.C", 43, 'lookup<scalar>("deltaT"'),
    "maxCo": ("../applications/modules/fluidSolver/fluidSolver.C", 56, 'lookupOrDefault<scalar>("maxCo"'),
    "maxDeltaT": ("../applications/modules/fluidSolver/fluidSolver.C", 60, 'lookup<scalar>("maxDeltaT"'),
    "fmdt.maxCo": ("../applications/modules/fluidSolver/functionObjects/fluidMaxDeltaT/fluidMaxDeltaT.C", 76,
                   "Function1<scalar>::New"),
    "tc.default": ("OpenFOAM/db/functionObjects/timeControl/timeControl.C", 115,
                   "timeControl_ = timeControls::timeStep;"),
    "tc.timeStep": ("OpenFOAM/db/functionObjects/timeControl/timeControl.C", 122,
                    "intervalSteps_ = dict.lookupOrDefault<label>(intervalName, 0);"),
    "tc.writeTime": ("OpenFOAM/db/functionObjects/timeControl/timeControl.C", 129,
                     "intervalSteps_ = dict.lookupOrDefault<label>(intervalName, 1);"),
    "tc.scalar": ("OpenFOAM/db/functionObjects/timeControl/timeControl.C", 138,
                  "interval_ = dict.lookup<scalar>(intervalName, time_.userUnits());"),
    "tc.start": ("OpenFOAM/db/functionObjects/timeControl/timeControl.C", 89,
                 'dict.readIfPresent("startTime", time().userUnits(), startTime_);'),
    "tc.end": ("OpenFOAM/db/functionObjects/timeControl/timeControl.C", 90,
               'dict.readIfPresent("endTime", time().userUnits(), endTime_);'),
    "probes": ("sampling/probes/probes.C", 299, 'dict.lookup("probeLocations") >> *this;'),
    "plane.point": ("meshTools/zoneGenerators/face/plane/plane_zoneGenerator.C", 67,
                    'dict.lookup<vector>("point", dimLength)'),
    "plane.normal": ("meshTools/zoneGenerators/face/plane/plane_zoneGenerator.C", 68,
                     'dict.lookup<vector>("normal", dimless)'),
    "nOuter": ("finiteVolume/cfdTools/general/solutionControl/pimpleControl/pimpleLoop/pimpleLoop.C", 40,
               'lookupOrDefault<label>("nOuterCorrectors", 1)'),
    "nCorr": ("finiteVolume/cfdTools/general/solutionControl/pisoControl/pisoControl.C", 47,
              'lookupOrDefault<label>("nCorrectors", 1)'),
    "nNonOrth": ("finiteVolume/cfdTools/general/solutionControl/solutionControl/"
                 "nonOrthogonalSolutionControl/nonOrthogonalSolutionControl.C", 48,
                 'lookupOrDefault<label>("nNonOrthogonalCorrectors", 0)'),
    "refCell": ("finiteVolume/cfdTools/general/findRefCell/findRefCell.C", 52, "dict.lookup<label>(refCellName)"),
    "refValue": ("finiteVolume/cfdTools/general/findRefCell/findRefCell.C", 119,
                 "dict.lookup<scalar>(refValueName)"),
    "maxIter": ("OpenFOAM/matrices/lduMatrix/lduMatrix/lduMatrixSolver.C", 160,
                'lookupOrDefault<label>("maxIter", defaultMaxIter_)'),
    "minIter": ("OpenFOAM/matrices/lduMatrix/lduMatrix/lduMatrixSolver.C", 161,
                'lookupOrDefault<label>("minIter", 0)'),
    "tolerance": ("OpenFOAM/matrices/lduMatrix/lduMatrix/lduMatrixSolver.C", 162,
                  'lookupOrDefault<scalar>("tolerance", 1e-6)'),
    "relTol": ("OpenFOAM/matrices/lduMatrix/lduMatrix/lduMatrixSolver.C", 163,
               'lookupOrDefault<scalar>("relTol", 0)'),
    "residual": ("finiteVolume/cfdTools/general/solutionControl/convergenceControl/"
                 "singleRegionConvergenceControl/singleRegionConvergenceControl.C", 69,
                 "rd.absTol = residualDict.lookup<scalar>(fName);"),
    "relax": ("OpenFOAM/matrices/solution/solution.C", 77, "relaxDict.lookup<scalar>(e)"),
    "bm.label": ("mesh/blockMesh/blockMeshTools/blockMeshTools.C", 38, "if (t.isLabel())"),
    "bm.illegal": ("mesh/blockMesh/blockMeshTools/blockMeshTools.C", 67, '<< "Illegal token " << t.info()'),
    "bm.hex": ("mesh/blockMesh/blockDescriptor/blockDescriptor.C", 214, "blockMeshTools::read<label>"),
    "bm.density.decl": ("mesh/blockMesh/blockDescriptor/blockDescriptor.H", 98, "Vector<label> density_;"),
    "bm.density": ("mesh/blockMesh/blockDescriptor/blockDescriptor.C", 247, "is >> density_;"),
    "bm.edge": ("mesh/blockMesh/blockEdges/blockEdge/blockEdge.C", 62, "start_(blockVertex::read(is, dict)),"),
    "bm.face": ("mesh/blockMesh/blockMesh/blockMeshTopology.C", 304, "blockMeshTools::read<face>"),
}


def cite(*ids):
    return "; ".join(f"{Path(CITE[i][0]).name}:{CITE[i][1]}" for i in ids)


LABEL_IO = "label: int32IO.C:55 / int64IO.C:55 refuse a non-integer token"
INT_TYPES = {
    "stopTime": f"time_t = int64_t ({cite('clock.decl', 'clock.read')}; {cite('int64')} refuses a non-integer token)",
    "writePrecision": f"unsigned int ({cite('writePrecision')}; {cite('uint32')} refuses a non-integer token)",
    "timePrecision": f"int ({cite('timePrecision.decl', 'timePrecision')}; {cite('int32')} refuses a non-integer token)",
    "purgeWrite": f"label ({cite('purgeWrite.decl', 'purgeWrite')}; {LABEL_IO})",
    "writeInterval@timeStep": (f"scalar read ({cite('writeInterval')}) used under writeControl timeStep as a step "
                               f"count, rounded to the nearest integer without a message ({cite('writeInterval.round')})"),
    "fo.interval": (f"label under a timeStep/writeTime control, and timeStep is the default "
                    f"({cite('tc.default', 'tc.timeStep', 'tc.writeTime')}; {LABEL_IO})"),
    "nOuterCorrectors": f"label ({cite('nOuter')}; {LABEL_IO})",
    "nCorrectors": f"label ({cite('nCorr')}; {LABEL_IO})",
    "nNonOrthogonalCorrectors": f"label ({cite('nNonOrth')}; {LABEL_IO})",
    "RefCell": f"label ({cite('refCell')}; {LABEL_IO})",
    "maxIter": f"label ({cite('maxIter')}; {LABEL_IO})",
    "minIter": f"label ({cite('minIter')}; {LABEL_IO})",
    "bm.vertex": (f"label or variable ({cite('bm.hex', 'bm.edge', 'bm.face')}; {cite('bm.label', 'bm.illegal')}: "
                  f"FatalIOError \"Illegal token ... when trying to read label\")"),
    "bm.density": f"Vector<label> ({cite('bm.density.decl', 'bm.density')}; {LABEL_IO})",
}
INT, SCALAR = "int", "scalar"
STEP_CONTROLS = ("timeStep", "writeTime", "outputTime")
TIME_CONTROLS = ("runTime", "adjustableRunTime", "clockTime", "cpuTime")
EDGE_TYPES = ("arc", "spline", "polyLine", "BSpline", "line", "projectCurve", "bezier")


# ---------------------------------------------------------------- parsing

TOKEN = re.compile(r'"(?:[^"\\]|\\.)*"|[{}()\[\];]|[^\s{}()\[\];"]+')


def strip_comments(text):
    out, i, n = [], 0, len(text)
    while i < n:
        c = text[i]
        if c == '"':
            j = i + 1
            while j < n and text[j] != '"':
                j += 2 if text[j] == "\\" else 1
            out.append(text[i:j + 1])
            i = j + 1
        elif text.startswith("//", i):
            j = text.find("\n", i)
            i = n if j < 0 else j
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            out.append("\n" * text.count("\n", i, n if j < 0 else j))
            i = n if j < 0 else j + 2
        else:
            out.append(c)
            i += 1
    return "".join(out)


def parse(text):
    """[(keypath, value tokens, line)] for every primitive entry of an
    OpenFOAM dictionary; a sub-dictionary's entries carry its key."""
    t = strip_comments(text)
    toks, line, last = [], 1, 0
    for m in TOKEN.finditer(t):
        line += t.count("\n", last, m.start())
        last = m.start()
        toks.append((m.group(0), line))
    out = []

    def body(i, path, stop):
        while i < len(toks):
            tok, ln = toks[i]
            if tok == stop:
                return i + 1
            if tok == ";":
                i += 1
                continue
            if tok.startswith("#"):
                i += 2
                continue
            if i + 1 < len(toks) and toks[i + 1][0] == "{":
                i = body(i + 2, path + (tok,), "}")
                continue
            vals, depth, j = [], 0, i + 1
            while j < len(toks):
                v = toks[j][0]
                if v in ("(", "[", "{"):
                    depth += 1
                elif v in (")", "]", "}"):
                    if depth == 0:
                        break
                    depth -= 1
                elif v == ";" and depth == 0:
                    break
                vals.append(v)
                j += 1
            out.append((path + (tok,), vals, ln))
            i = j + 1 if j < len(toks) and toks[j][0] == ";" else j
        return i

    body(0, (), None)
    return out


def numeric(vals):
    return any(NUM_TOKEN.match(v) for v in vals)


# ---------------------------------------------------------------- the rules

def classify_controldict(path, byp):
    """(INT, type text) | (SCALAR, source) | None for a numeric controlDict entry."""
    if len(path) == 1:
        k = path[0]
        if k in ("writePrecision", "timePrecision", "purgeWrite"):
            return INT, INT_TYPES[k]
        if k == "writeInterval":
            wc = (byp.get(("writeControl",)) or [None])[0]
            if wc == "timeStep":
                return INT, INT_TYPES["writeInterval@timeStep"]
            if wc in TIME_CONTROLS:
                return SCALAR, cite("writeInterval")
            return None
        if k in ("startTime", "endTime", "deltaT", "maxCo", "maxDeltaT"):
            return SCALAR, cite(k)
        return None
    if path[0] == "functions" and len(path) >= 3:
        obj, sub = path[1], path[2:]
        typ = (byp.get(("functions", obj, "type")) or [None])[0]
        k = sub[-1]
        if sub == ("stopTime",) and typ == "stopAtClockTime":
            return INT, INT_TYPES["stopTime"]
        if sub in (("writeInterval",), ("executeInterval",)):
            prefix = k[: -len("Interval")]
            ctl = (byp.get(("functions", obj, prefix + "Control")) or ["timeStep"])[0]
            if ctl in STEP_CONTROLS:
                return INT, INT_TYPES["fo.interval"] + f" [{prefix}Control {ctl}]"
            if ctl in TIME_CONTROLS:
                return SCALAR, cite("tc.scalar")
            return None
        if sub in (("startTime",), ("endTime",)):
            return SCALAR, cite("tc.start" if k == "startTime" else "tc.end")
        if sub == ("maxCo",) and typ == "fluidMaxDeltaT":
            return SCALAR, cite("fmdt.maxCo")
        if sub == ("probeLocations",) and typ == "probes":
            return SCALAR, cite("probes")
        if sub in (("faceZone", "point"), ("faceZone", "normal")):
            return SCALAR, cite("plane." + k)
    return None


def classify_fvsolution(path, byp):
    k = path[-1]
    if path[0] in ("PIMPLE", "PISO", "SIMPLE") and len(path) == 2:
        if k in ("nOuterCorrectors", "nCorrectors", "nNonOrthogonalCorrectors"):
            return INT, INT_TYPES[k]
        if k.endswith("RefCell"):
            return INT, INT_TYPES["RefCell"]
        if k.endswith("RefValue"):
            return SCALAR, cite("refValue")
        return None
    if path[0] == "solvers" and len(path) == 3:
        if k in ("maxIter", "minIter"):
            return INT, INT_TYPES[k]
        if k in ("tolerance", "relTol"):
            return SCALAR, cite(k)
        return None
    if path[0] == "relaxationFactors":
        return SCALAR, cite("relax")
    return None


def classify_fvsolution_stock(path, byp):
    """Y_MM's steady child (stock incompressibleFluid, SIMPLE): residualControl/<field> is a scalar tolerance."""
    if path[0] == "SIMPLE" and len(path) == 3 and path[1] == "residualControl":
        return SCALAR, cite("residual")
    return classify_fvsolution(path, byp)


def is_stock(child):
    """A stock-solver child: child.json mm_role 'steady' (Y_MM) or ax_role 'steady' (AX_RET), as check_refused_dictionary_values.py. Narrow on purpose."""
    f = child / "child.json"
    if not f.is_file():
        return False
    spec = json.loads(f.read_text())
    return spec.get("mm_role") == "steady" or spec.get("ax_role") == "steady"


def solver_integer_keys():
    """{key: 'file:line type'} for every key the solver reads as an integer:
    lookup/lookupOrDefault/readIfPresent<integer type>("key"), and a label/int
    member initialised from X.lookup("key")."""
    types = r"label|int|int32_t|int64_t|uLabel|unsigned(?:\s+int)?|time_t"
    tmpl = re.compile(r"\b(?:lookup|lookupOrDefault|lookupOrAddDefault|readIfPresent)\s*<\s*(" + types
                      + r")\s*>\s*\(\s*\"(\w+)\"")
    decl = re.compile(r"(?m)^\s*(?:const\s+)?(" + types + r")\s+(\w+_)\s*;")
    member = re.compile(r"\b(\w+_)\s*\(\s*\w+\.lookup\s*\(\s*\"(\w+)\"\s*\)\s*\)")
    files = sorted(list(SOLVER_DIR.glob("*.C")) + list(SOLVER_DIR.glob("*.H")))
    members = {}
    for f in files:
        for m in decl.finditer(f.read_text(errors="replace")):
            members[m.group(2)] = m.group(1)
    keys = {}
    for f in files:
        text = f.read_text(errors="replace")
        for m in tmpl.finditer(text):
            keys.setdefault(m.group(2), f"{f.name}:{text.count(chr(10), 0, m.start()) + 1} "
                                        f"lookup<{m.group(1)}>")
        for m in member.finditer(text):
            if m.group(1) in members:
                keys.setdefault(m.group(2), f"{f.name}:{text.count(chr(10), 0, m.start()) + 1} "
                                            f"{members[m.group(1)]} {m.group(1)}")
    return keys


def list_items(vals, i):
    """vals[i] == '(': (items at depth 1, index after the matching ')')."""
    items, depth, j = [], 0, i
    while j < len(vals):
        v = vals[j]
        if v == "(":
            depth += 1
        elif v == ")":
            depth -= 1
            if depth == 0:
                return items, j + 1
        elif depth == 1:
            items.append(v)
        j += 1
    return items, j


def blockmesh_failures(path, vals):
    """[(what, token, type key)] for the label slots of blocks/edges/boundary."""
    bad = []
    label_ok = lambda v: INT_TOKEN.match(v) or IDENT.match(v)
    if path == ("blocks",):
        i = 0
        while i < len(vals):
            if vals[i] == "hex" and i + 1 < len(vals) and vals[i + 1] == "(":
                items, i = list_items(vals, i + 1)
                bad += [("blocks hex vertex", v, "bm.vertex") for v in items if not label_ok(v)]
                if i < len(vals) and IDENT.match(vals[i]) and i + 1 < len(vals) and vals[i + 1] == "(":
                    i += 1
                if i < len(vals) and vals[i] == "(":
                    items, i = list_items(vals, i)
                else:
                    items, i = vals[i:i + 3], i + 3
                bad += [("blocks hex cell count", v, "bm.density") for v in items if not INT_TOKEN.match(v)]
            else:
                i += 1
    elif path == ("edges",):
        depth = 0
        for i, v in enumerate(vals):
            if v == "(":
                depth += 1
            elif v == ")":
                depth -= 1
            elif depth == 1 and v in EDGE_TYPES:
                bad += [("edges " + v + " end", e, "bm.vertex") for e in vals[i + 1:i + 3] if not label_ok(e)]
    elif path == ("boundary",):
        i = 0
        while i < len(vals):
            if vals[i] == "faces" and i + 1 < len(vals) and vals[i + 1] == "(":
                depth, j = 0, i + 1
                while j < len(vals):
                    v = vals[j]
                    if v == "(":
                        depth += 1
                    elif v == ")":
                        depth -= 1
                        if depth == 0:
                            break
                    elif depth == 2 and not label_ok(v):
                        bad.append(("boundary face vertex", v, "bm.vertex"))
                    j += 1
                i = j
            i += 1
    return bad


# ---------------------------------------------------------------- the tree

def children(controls):
    found = []

    def walk(node):
        if isinstance(node, dict):
            if "child_id" in node:
                found.append(node["child_id"])
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for value in node:
                walk(value)

    walk(controls)
    return found


FILES = ("system/controlDict", "system/fvSolution", "system/blockMeshDict", "constant/phaseClotProperties")


def is_int_token(vals, unsigned=False):
    return len(vals) == 1 and (UINT_TOKEN if unsigned else INT_TOKEN).match(vals[0]) is not None


def check_child(child, int_keys, counts):
    bad = []
    stock = is_stock(child)
    for rel in FILES:
        if stock and rel == "constant/phaseClotProperties":
            continue
        f = child / rel
        if not f.is_file():
            bad.append(f"{child.name}: {rel} was not generated")
            continue
        entries = parse(f.read_text(errors="replace"))
        byp = {p: v for p, v, _ in entries}
        for path, vals, line in entries:
            shown = " ".join(vals)
            where = f"{child.name}: {rel}:{line} {'/'.join(path)} = {shown if len(shown) <= 60 else shown[:57] + '...'!r}"
            if rel == "system/blockMeshDict":
                for what, tok, tkey in blockmesh_failures(path, vals):
                    bad.append(f"{where}: {what} {tok!r} is not an integer token; type {INT_TYPES[tkey]}")
                if path in (("blocks",), ("edges",), ("boundary",)):
                    counts["blockMeshDict label lists"] = counts.get("blockMeshDict label lists", 0) + 1
                continue
            if not numeric(vals):
                continue
            if rel == "constant/phaseClotProperties":
                if path[-1] in int_keys:
                    counts["phaseClotProperties " + path[-1]] = counts.get("phaseClotProperties " + path[-1], 0) + 1
                    if not is_int_token(vals):
                        bad.append(f"{where}: not an integer token; type: the solver reads it as an integer "
                                   f"({int_keys[path[-1]]}; {LABEL_IO})")
                continue
            rule = (classify_controldict if rel == "system/controlDict"
                    else classify_fvsolution_stock if stock else classify_fvsolution)(path, byp)
            if rule is None:
                bad.append(f"{where}: an UNCLASSIFIED numeric entry: find its OpenFOAM-13 type and add a rule "
                           f"to {Path(__file__).name}")
                continue
            kind, why = rule
            if kind == INT:
                tag = "/".join(p if not (rel.endswith("controlDict") and i == 1 and path[0] == "functions")
                               else "<fo>" for i, p in enumerate(path))
                counts[rel.split("/")[-1] + " " + tag] = counts.get(rel.split("/")[-1] + " " + tag, 0) + 1
                if not is_int_token(vals, unsigned=path[-1] == "writePrecision"):
                    bad.append(f"{where}: not an integer token; type {why}")
    return bad


def tree_failures(runs, want_ids, int_keys, counts=None):
    counts = {} if counts is None else counts
    have = sorted(p.name for p in runs.iterdir() if p.is_dir()) if runs.is_dir() else []
    bad = []
    if sorted(want_ids) != have:
        bad.append(f"the generated children {len(have)} differ from the controls' {len(want_ids)}: "
                   f"missing {sorted(set(want_ids) - set(have))[:5]}, extra {sorted(set(have) - set(want_ids))[:5]}")
    for name in have:
        bad += check_child(runs / name, int_keys, counts)
    if not bad and not counts:
        bad.append("no integer-typed entry was examined in any child: the parser or the rules are broken")
    return bad


def citation_failures(cites=CITE):
    if not OF_SRC.is_dir():
        return None
    bad = []
    for cid, (rel, line, text) in cites.items():
        f = OF_SRC / rel
        lines = f.read_text(errors="replace").splitlines() if f.is_file() else []
        got = lines[line - 1] if 0 < line <= len(lines) else None
        if got is None or text not in got:
            bad.append(f"citation {cid}: {rel}:{line} reads {got!r}, not {text!r}")
    return bad


def generate(work, generator=None, controls=None):
    root = work / "cases"
    case = root / CASE.name
    shutil.copytree(CASE, case, ignore=shutil.ignore_patterns("runs", "__pycache__", ".*"))
    shutil.copytree(GATE, root / GATE.name, ignore=shutil.ignore_patterns("__pycache__"))
    if generator is not None:
        shutil.copyfile(generator, case / "scripts" / "create_cases.py")
    if controls is not None:
        shutil.copyfile(controls, case / "constant" / "mainCaseControls.json")
    rc, text, _sets = generate_whole_matrix.generate_whole(case, cwd=case)      # S33: in launch sets where the per-launch-set cap refuses an unfiltered launch
    if rc != 0:
        raise SystemExit(f"generator exit {rc}: {text[-800:]}")
    return case / "runs"


def scratch_dir():
    base = os.environ.get("CHECK_SCRATCH")
    return Path(tempfile.mkdtemp(prefix="of_int_", dir=base))


# ---------------------------------------------------------------- self-test

def self_test():
    missed = []
    int_keys = solver_integer_keys()
    if "beCorrectors" not in int_keys:
        print(f"self-test: the solver derivation lost beCorrectors (lookupOrDefault<label>): {sorted(int_keys)}")
        return 1
    cites = citation_failures()
    if cites:
        print("self-test: the OpenFOAM-13 citations already fail:\n  " + "\n  ".join(cites))
        return 1
    if cites is not None:
        stale = dict(CITE, clock_read=(CITE["clock.read"][0], CITE["clock.read"][1] + 1, CITE["clock.read"][2]))
        ok = bool(citation_failures(stale))
        print(f"  mutation {'caught' if ok else 'NOT CAUGHT'}: a citation moved one line off its source")
        if not ok:
            missed.append("stale citation")
    else:
        print(f"  (no OpenFOAM-13 source at {OF_SRC}: the citations are not re-read)")
    work = scratch_dir()
    try:
        runs = generate(work)
        ids = children(json.loads(CONTROLS.read_text()))
        base = tree_failures(runs, ids, int_keys)
        if base:
            print("self-test: the generated tree already fails:\n  " + "\n  ".join(base[:20]))
            return 1
        print("  no-op: the unmutated tree passes")
        kids = sorted(p for p in runs.iterdir() if p.is_dir())
        clot_kids = [k for k in kids if not is_stock(k)]   # the stock steady children (AX_STEADY sorts first) carry no PIMPLE, no phaseClotProperties
        clot0 = clot_kids[0]

        def pick(rel, pattern, pool=clot_kids):
            for k in pool:
                if re.search(pattern, (k / rel).read_text()):
                    return k / rel
            raise SystemExit(f"self-test: no child's {rel} matches {pattern!r}; the mutation has no site")

        def run(path, edit, label, tag, refuse=True):
            saved = path.read_text()
            new = edit(saved)
            if new == saved:
                print(f"  mutation NOT APPLIED: {label}")
                missed.append(label)
                return
            path.write_text(new)
            try:
                got = tree_failures(runs, ids, int_keys)
            finally:
                path.write_text(saved)
            if refuse:
                ok = bool(got) and all(tag in g for g in got)
                print(f"  mutation {'refused' if ok else 'NOT REFUSED'}: {label}"
                      + (f"\n      {got[0]}" if got else ""))
            else:
                ok = not got
                print(f"  mutation {'accepted' if ok else 'NOT ACCEPTED'}: {label}"
                      + ("" if ok else f"\n      {got[0]}"))
            if not ok:
                missed.append(label)

        def sub1(pattern, repl):
            return lambda t: re.sub(pattern, repl, t, count=1, flags=re.M)

        w35 = runs / "W_35" / "system" / "controlDict"
        if not w35.is_file():
            w35 = clot0 / "system" / "controlDict"
        failed = FAILED_CONTROLDICT.read_text()
        run(w35, lambda t: failed, f"the real failed controlDict ({FAILED_CONTROLDICT.name}) as {w35.parent.parent.name}'s",
            "functions/wallBudget/stopTime = '34999.92000000001': not an integer token; type time_t")
        run(w35, lambda t: failed.replace("34999.92000000001", "34999"),
            "the same controlDict with stopTime 34999 (whole seconds)", "", refuse=False)
        cd = clot0 / "system" / "controlDict"
        run(cd, sub1(r"^(writePrecision\s+)17;", r"\g<1>17.0;"), "writePrecision 17.0", "writePrecision = '17.0'")
        run(cd, sub1(r"^(timePrecision\s+)(\d+);", r"\g<1>\g<2>.5;"), "timePrecision fractional", "timePrecision")
        run(cd, sub1(r"^(purgeWrite\s+)(\d+);", r"\g<1>\g<2>.0;"), "purgeWrite with a decimal point", "purgeWrite")
        # the stock steady children (AX_STEADY, MCA_STEADY) are the ones with a top-level writeControl timeStep; the clot children use adjustableRunTime
        ts = pick("system/controlDict", r"(?m)^writeControl\s+timeStep;", kids)
        run(ts, sub1(r"^(writeInterval\s+)(\d+);", r"\g<1>\g<2>.5;"),
            f"top-level writeInterval fractional under writeControl timeStep ({ts.parent.parent.name})",
            ".5': not an integer token; type scalar read")
        fo = pick("system/controlDict", r"writeControl\s+timeStep;\n\s*writeInterval\s+1;")
        run(fo, sub1(r"(writeControl\s+timeStep;\n\s*writeInterval\s+)1;", r"\g<1>1.5;"),
            f"a function object's writeInterval 1.5 under writeControl timeStep ({fo.parent.parent.name})",
            "[writeControl timeStep]")
        run(fo, sub1(r"\n\s*writeControl\s+timeStep;(\n\s*writeInterval\s+)1;", r"\g<1>2.5;"),
            "a function object's writeInterval 2.5 with no writeControl (timeStep by default)",
            "[writeControl timeStep]")
        run(cd, sub1(r"(type\s+stopAtClockTime;)", r"\g<1>\n        executeInterval 2.5;"),
            "a function object's executeInterval 2.5 with no executeControl",
            "executeInterval = '2.5': not an integer token")
        sol = clot0 / "system" / "fvSolution"
        run(sol, sub1(r"(nOuterCorrectors\s+)(\d+);", r"\g<1>\g<2>.0;"), "PIMPLE nOuterCorrectors with a decimal point",
            "nOuterCorrectors")
        run(sol, sub1(r"(nCorrectors\s+)(\d+);", r"\g<1>\g<2>.5;"), "PIMPLE nCorrectors fractional", "PIMPLE/nCorrectors")
        run(sol, sub1(r"(nNonOrthogonalCorrectors\s+)(\d+);", r"\g<1>\g<2>e0;"),
            "PIMPLE nNonOrthogonalCorrectors in exponent form", "nNonOrthogonalCorrectors")
        run(sol, sub1(r"(pRefCell\s+)(\d+);", r"\g<1>\g<2>.5;"), "PIMPLE pRefCell fractional", "pRefCell")
        run(sol, sub1(r"(minIter\s+)(\d+);", r"\g<1>\g<2>.5;"), "a solver's minIter fractional", "/minIter")
        run(sol, sub1(r"(maxIter\s+)(\d+);", r"\g<1>\g<2>.0;"), "a solver's maxIter with a decimal point", "/maxIter")
        pcp = clot0 / "constant" / "phaseClotProperties"
        run(pcp, sub1(r"^(beCorrectors\s+)(\d+);", r"\g<1>\g<2>.0;"),
            "phaseClotProperties beCorrectors with a decimal point (solver lookupOrDefault<label>)", "beCorrectors")
        bm = pick("system/blockMeshDict", r"\barc\b")
        run(bm, sub1(r"(hex\s*\(\s*\d+(?:\s+\d+){7}\s*\)\s*\(\s*)(\d+)", r"\g<1>\g<2>.5"),
            "a blockMeshDict hex cell count fractional", "blocks hex cell count")
        run(bm, sub1(r"(hex\s*\(\s*)(\d+)", r"\g<1>\g<2>.0"), "a blockMeshDict hex vertex label with a decimal point", "blocks hex vertex")
        run(bm, sub1(r"(\barc\s+)(\d+)", r"\g<1>\g<2>.0"), "a blockMeshDict arc end label with a decimal point",
            "edges arc end")
        run(bm, sub1(r"(faces\s*\(\s*\(\s*)(\d+)", r"\g<1>\g<2>.0"), "a blockMeshDict boundary face label with a decimal point",
            "boundary face vertex")
        run(cd, lambda t: t.rstrip("\n") + "\n\nfooSteps 3;\n", "an unclassified numeric controlDict entry", "UNCLASSIFIED")
        run(sol, sub1(r"(p\s*\{\s*solver GAMG;)", r"\g<1> nCellsInCoarsestLevel 10;"),
            "an unclassified numeric fvSolution solver entry", "UNCLASSIFIED")
        wo = pick("system/controlDict", r"type\s+writeObjects;[^}]*writeControl\s+adjustableRunTime;")
        run(wo, sub1(r"(writeControl\s+adjustableRunTime;\n\s*writeInterval\s+)[^;]+;", r"\g<1>0.003;"),
            f"writeObjects writeInterval 0.003 under adjustableRunTime ({wo.parent.parent.name})", "", refuse=False)
        adj = pick("system/controlDict", r"(?m)^writeControl\s+adjustableRunTime;")
        run(adj, sub1(r"^(writeInterval\s+)[^;]+;", r"\g<1>0.0125;"),
            "top-level writeInterval 0.0125 under adjustableRunTime", "", refuse=False)
        run(cd, sub1(r"^(deltaT\s+)[^;]+;", r"\g<1>2.5e-06;"), "deltaT 2.5e-06", "", refuse=False)
        # Y_MM's stock steady child: residualControl is classified, phaseClotProperties is not required of it, and only of it
        st = runs / "MCA_STEADY"
        if not (st / "child.json").is_file():
            print("  mutation NOT APPLIED: no MCA_STEADY child to test the stock-solver rule on")
            missed.append("stock child")
        else:
            cj = st / "child.json"
            saved_cj = cj.read_text()
            cj.write_text(saved_cj.replace('"mm_role": "steady"', '"mm_role": "gate"'))
            try:
                got = tree_failures(runs, ids, int_keys)
            finally:
                cj.write_text(saved_cj)
            ok = any("MCA_STEADY: constant/phaseClotProperties was not generated" in g for g in got)
            print(f"  mutation {'refused' if ok else 'NOT REFUSED'}: MCA_STEADY not marked mm_role steady still needs constant/phaseClotProperties")
            if not ok:
                missed.append("unmarked steady child")
            victim = clot0 / "constant" / "phaseClotProperties"
            saved = victim.read_text()
            victim.unlink()
            try:
                got = tree_failures(runs, ids, int_keys)
            finally:
                victim.write_text(saved)
            ok = bool(got) and all("constant/phaseClotProperties was not generated" in g for g in got)
            print(f"  mutation {'refused' if ok else 'NOT REFUSED'}: a clot child without constant/phaseClotProperties"
                  + (f"\n      {got[0]}" if got else ""))
            if not ok:
                missed.append("clot child without phaseClotProperties")
            # AX_RET's stock steady child: the same rule keys on ax_role; unmarked, it needs phaseClotProperties like a clot child
            ax = runs / "AX_STEADY"
            if not (ax / "child.json").is_file():
                print("  mutation NOT APPLIED: no AX_STEADY child to test the ax stock-solver rule on")
                missed.append("ax stock child")
            else:
                acj = ax / "child.json"
                saved_acj = acj.read_text()
                acj.write_text(saved_acj.replace('"ax_role": "steady"', '"ax_role": "gate"'))
                try:
                    got = tree_failures(runs, ids, int_keys)
                finally:
                    acj.write_text(saved_acj)
                ok = any("AX_STEADY: constant/phaseClotProperties was not generated" in g for g in got)
                print(f"  mutation {'refused' if ok else 'NOT REFUSED'}: AX_STEADY not marked ax_role steady still needs constant/phaseClotProperties")
                if not ok:
                    missed.append("unmarked ax steady child")
            run(clot0 / "system" / "fvSolution",
                lambda t: t.rstrip("\n") + "\n\nSIMPLE\n{\n    residualControl\n    {\n        p 1e-06;\n    }\n}\n",
                "a clot child with a SIMPLE residualControl (only the stock steady child is classified)", "UNCLASSIFIED")
    finally:
        shutil.rmtree(work, ignore_errors=True)
    if missed:
        print(f"self-test: FAILED ({len(missed)} mutation(s) not as required): {missed}")
        return 1
    print("self-test OK: the real failed controlDict and a fraction in every integer-typed class are refused, "
          "unclassified entries are refused, fractional scalars are accepted, the no-op passes")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--generator", type=Path, help="run this create_cases.py instead of the tree's")
    ap.add_argument("--controls", type=Path, help="with this mainCaseControls.json")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    int_keys = solver_integer_keys()
    problems = []
    if "beCorrectors" not in int_keys:
        problems.append(f"the solver derivation lost beCorrectors (lookupOrDefault<label>): {sorted(int_keys)}")
    cites = citation_failures()
    problems += cites or []
    controls = args.controls or CONTROLS
    ids = children(json.loads(controls.read_text()))
    counts = {}
    work = scratch_dir()
    try:
        runs = generate(work, args.generator, args.controls)
        problems += tree_failures(runs, ids, int_keys, counts)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    if problems:
        for m in problems:
            print("FAIL: " + m)
        return 1
    print(f"OK: {len(ids)} children; {sum(counts.values())} integer-typed entries are integer tokens "
          f"({len(counts)} entry classes; solver integer keys {sorted(int_keys)}); "
          + ("OpenFOAM-13 citations re-read: " + str(len(CITE)) if cites is not None
             else f"citations NOT re-read (no OpenFOAM-13 source at {OF_SRC})"))
    for k in sorted(counts):
        print(f"  {counts[k]:5d}  {k}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
