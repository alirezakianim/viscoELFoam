#!/usr/bin/env python3
"""Late-slide probe measuring key wiring guard (design 2026-11-24-probe-late-slide.md rev. 1a, DECISIONS D2): each property of the
tearIndicatorMin instrument asserted against the solver source text. `python3 -B check_probe_tear_gate_wiring.py [root]` runs the
properties; with --mutate it also mutates the source once per property in memory and demands that each mutant FAIL."""
import re, sys
from pathlib import Path
root = Path(sys.argv[1]) if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else Path(__file__).resolve().parents[1]
C = (root / "user-applications/phaseClotAxisymmetricFluid/phaseClotAxisymmetricFluid.C").read_text()
H = (root / "user-applications/phaseClotAxisymmetricFluid/phaseClotAxisymmetricFluid.H").read_text()
flat = lambda t: re.sub(r"\s+", "", re.sub(r"//[^\n]*", "", t))  # comments and whitespace out
BEACC_END = '"rev. 2.1 D7; physics 06)." << exit(FatalError);'
def props(c, h):
    fc, fh = flat(c), flat(h)
    gate = re.search(r'if\(tearGate_\)\{tearIndicatorMin_=phaseClotProperties_\.lookup<scalar>\("tearIndicatorMin"\);'
                     r'if\(!\(tearIndicatorMin_==0\.5\)\)\{FatalErrorInFunction<<[^;]*<<exit\(FatalError\);\}'
                     r'Info<<"PHASE_CLOT_MEASURING_KEYtearIndicatorMin="<<tearIndicatorMin_<<"\(measuringinstrument,notamodeloption\)"<<endl;\}', fc)
    rup, end = c.find('Info<< "PHASE_CLOT_RUPTURE time="'), c.find("void Foam::solvers::phaseClotAxisymmetricFluid::syncDamageFromPartition")
    tg = c.find('Info<< "PHASE_CLOT_TEARGATE time="')
    return [
     ("ctor: the flag is found(), nothing else", fc.count('tearGate_=phaseClotProperties_.found("tearIndicatorMin");') == 1),
     ("ctor: read, refusal and echo all inside if(tearGate_)", gate is not None and len(re.findall(r"tearIndicatorMin_=(?!=)", fc)) == 1 and fc.count("PHASE_CLOT_MEASURING_KEY") == 1),
     ("ctor: refused unless exactly 0.5 (NaN refused too)", fc.count("if(!(tearIndicatorMin_==0.5)){FatalErrorInFunction") == 1),
     ("ctor: read after the beAccuracyEpsilon validation block (Rev. 1a 9a)", 0 < c.find(BEACC_END) < c.find('tearGate_ = phaseClotProperties_.found(')),
     ("law: gated only where ind < tearIndicatorMin", fc.count("constbooltearGated=tearGate_&&indI[celli]<tearIndicatorMin_;") == 1),
     ("law: a gated cell keeps ds; ungated is today's max(ds, dsLaw)", fc.count("constscalardsNew=tearGated?ds:max(ds,dsLawL);") == 1 and fc.count("constscalardsLawL=sLayer<1?1.0-(1.0-ds)*(1.0-sLayer):dsLaw;") == 1),
     ("count: a blocked raise is gated, dsLaw > ds, inside sC > 0, before the event", fc.count("if(sC>0){if(tearGated&&dsLaw>ds){++nBlocked;}if(dsNew>ds)") == 1),
     ("count: starts at 0 per call", fc.count("labelnNew=0,nNewBulk=0;labelnBlocked=0;") == 1 and fc.count("++nBlocked") == 1),
     ("bulk split is ind >= 0.5, the complement of the gate (G2: fringe events = 0)", fc.count("if(indI[celli]>=0.5){++nNewBulk;}") == 1),
     ("log: TEARGATE reduced and printed only under the flag", fc.count('if(tearGate_){reduce(nBlocked,sumOp<label>());Info<<"PHASE_CLOT_TEARGATEtime="<<runTime.userTimeValue()<<"blocked="<<nBlocked<<endl;}') == 1),
     ("log: TEARGATE after RUPTURE, inside ruptureOverstretchedNetwork", 0 < rup < tg < end and c.count("PHASE_CLOT_TEARGATE") == 1),
     ("absent = today: no other reader of the flag or the threshold (S50: the fifth is readTearLayer's refusal of the two together)", len(re.findall(r"\btearGate_\b", c)) == 5 and fc.count("if(tearGate_){FatalErrorInFunction<<\"phaseClotPropertieskey`tearLayerWidth`with\"") == 1 and len(re.findall(r"\btearIndicatorMin_\b", c)) == 5),
     ("header: bool tearGate_; scalar tearIndicatorMin_; body-assigned, not in the initialiser list",
      fh.count("booltearGate_;scalartearIndicatorMin_;") == 1 and not re.search(r"\b(tearGate_|tearIndicatorMin_)\(", c)),
    ]
def run(c, h):
    return [n for n, ok in props(c, h) if not ok]
def move_before_beacc(c):  # mutant: the read placed BEFORE the beAccuracyEpsilon block
    a = c.find("    // Late-slide probe (design"); b = c.find("    // S26 (CE ruling 2026-10-17", a); s = c.find("    // ---- S26 (design 2026-10-17-S26")
    blk = c[a:b]; return c[:s] + blk + c[s:a] + c[b:]
if __name__ == "__main__":
    bad = run(C, H); print("properties failing on the source:", bad or "none"); rc = 1 if bad else 0
    if "--mutate" in sys.argv:
        G = "    if (tearGate_)\n    {\n"
        M = [("M1 flag forced", C, 'tearGate_ = phaseClotProperties_.found("tearIndicatorMin");', "tearGate_ = true;"),
             ("M2 read outside the flag", C, G + "        tearIndicatorMin_ =", "    {\n        tearIndicatorMin_ ="),
             ("M3 refusal widened", C, "if (!(tearIndicatorMin_ == 0.5))", "if (!(tearIndicatorMin_ > 0))"),
             ("M4 read before beAccuracyEpsilon", C, None, move_before_beacc),
             ("M5 gate <= ", C, "tearGate_ && indI[celli] < tearIndicatorMin_;", "tearGate_ && indI[celli] <= tearIndicatorMin_;"),
             ("M6 gate not applied", C, "tearGated ? ds : max(ds, dsLawL);", "max(ds, dsLawL);"),      # S50: the target is dsLawL (dsLaw with the option off)
             ("M7 count every gated cell", C, "if (tearGated && dsLaw > ds) { ++nBlocked; }", "if (tearGated) { ++nBlocked; }"),
             ("M8 count not reset", C, "    label nBlocked = 0;\n", "    static label nBlocked = 0;\n"),
             ("M9 bulk split moved", C, "if (indI[celli] >= 0.5) { ++nNewBulk; }", "if (indI[celli] >= 0.4) { ++nNewBulk; }"),
             ("M10 TEARGATE unconditional", C, G + "        reduce(nBlocked", "    {\n        reduce(nBlocked"),
             ("M11 reduce dropped", C, "        reduce(nBlocked, sumOp<label>());\n", ""),
             ("M12 extra reader of the flag", C, "    scalar damageStepMax = 0;\n", "    scalar damageStepMax = tearGate_ ? 1 : 0;\n"),
             ("M13 header type", H, "        bool tearGate_;\n", "        label tearGate_;\n"),
             ("M14 initialiser-list entry", C, "    beSweepChange_(0.0),\n", "    tearGate_(false),\n    beSweepChange_(0.0),\n")]
        for name, base, a, b in M:
            if a is None:
                m = b(base)
            else:
                assert base.count(a) == 1, (name, "anchor not unique", base.count(a)); m = base.replace(a, b, 1)
            r = run(m, H) if base is C else run(C, m)
            print(f"mutant {name}: {'FAILS ' + str(r)[:90] if r else 'SURVIVES'}"); rc |= 0 if r else 2
    sys.exit(rc)
