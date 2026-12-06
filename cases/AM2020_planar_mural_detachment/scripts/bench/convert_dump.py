#!/usr/bin/env python3
"""S47 BATCH 108 benchmark: one solver dump -> one October capture (design 2026-12-05-S47 section 5 and its amendment;
step-cost docket DECISIONS R2).

The solver writes linearSystem_<i>/ as CSR (phaseClotAxisymmetricFluid.C 16711-16718: A_rowptr.int32, A_col.int32,
A_val.float64, b.float64, x.float64, ...; record.json 16744-16807). The October programs read <prefix>.Ap/.Ai/.Ax = CSC of A,
<prefix>.b and the optional <prefix>.x (bench_common.h loadCapture: int32 indices, float64 values). This writes them, the CSC
being the kernel's own cscOfCsr (blockCoupledKernel.H: rows ascending within each column), plus <prefix>.json = record.json
(rt12_check.py reads its n).

Then it reads the written files back and recomputes ||A x - b||_2 and ||b||_2 FROM THE CSC, each row summed in the order
the kernel's residualNorms sums it (s = -b_k, then + A_kj x_j for ascending j, the CSR order). Both must equal record.json's
rNorm and bNorm to 1e-12 relative, else the capture is deleted and the conversion REFUSED: a transposed or reordered matrix,
a lost value or a wrong b moves rNorm by many orders more than that (the sums of squares too run in the kernel's order).

  convert_dump.py DUMP_DIR OUT_PREFIX     exit 0 = converted and checked, 1 = REFUSED (reason printed), 2 = usage
  convert_dump.py --self-test             a synthetic CSR: CSC equal to scipy's tocsc (a lexsort without scipy), residual equal;
                                          four negatives refused
numpy only (scipy, when installed, as the self-test's reference).
"""
import json
import sys
from pathlib import Path

import numpy as np

REL = 1e-12
EXT = (".Ap", ".Ai", ".Ax", ".b", ".x", ".json")


def csc_of_csr(rowptr, col, val):
    """The kernel's cscOfCsr: column j lists its rows in ascending order (a stable sort of a row-major list by column)."""
    n = len(rowptr) - 1
    order = np.argsort(col, kind="stable")
    Ap = np.zeros(n + 1, np.int64)
    np.cumsum(np.bincount(col, minlength=n), out=Ap[1:])
    rows = np.repeat(np.arange(n, dtype=np.int32), np.diff(rowptr))
    return Ap.astype(np.int32), rows[order], val[order]


def norms_from_csc(Ap, Ai, Ax, x, b):
    """||A x - b||_2, ||b||_2 with every row summed as residualNorms does: s = -b_k, then + A_kj x_j, j ascending."""
    n = len(Ap) - 1
    cols = np.repeat(np.arange(n), np.diff(Ap))
    o = np.argsort(Ai, kind="stable")              # row-major, columns ascending within a row
    cnt = np.bincount(Ai, minlength=n)
    start = np.zeros(n, np.int64)
    np.cumsum(cnt[:-1], out=start[1:])
    s = -np.asarray(b, np.float64)
    for t in range(int(cnt.max()) if n else 0):    # term t of every row that has one: the per-row order is kept
        rows = np.flatnonzero(cnt > t)
        q = o[start[rows] + t]
        s[rows] += Ax[q] * x[cols[q]]
    b = np.asarray(b, np.float64)
    return float(np.sqrt(np.cumsum(s * s)[-1])), float(np.sqrt(np.cumsum(b * b)[-1]))   # the kernel's sequential r2 += s*s (np.sum is pairwise)


def refuse(why, prefix=None):
    if prefix is not None:
        for e in EXT:
            Path(str(prefix) + e).unlink(missing_ok=True)
    print(f"REFUSED: {why}", flush=True)
    return 1


def convert(dump, prefix, csc=csc_of_csr):
    dump = Path(dump)
    try:
        rec = json.loads((dump / "record.json").read_text())
    except (OSError, ValueError) as e:
        return refuse(f"{dump}/record.json unreadable: {e}")
    if (rec.get("index"), rec.get("value"), rec.get("endianness")) != ("int32", "float64", "little"):
        return refuse(f"{dump}: record.json says index {rec.get('index')}, value {rec.get('value')}, {rec.get('endianness')}-endian; this reads int32, float64, little")
    n, nnz = int(rec["n"]), int(rec["nnz"])
    want = {"A_rowptr.int32": 4 * (n + 1), "A_col.int32": 4 * nnz, "A_val.float64": 8 * nnz, "b.float64": 8 * n, "x.float64": 8 * n}
    for name, size in want.items():
        f = dump / name
        got = f.stat().st_size if f.is_file() else None
        if got != size or (rec.get("files") or {}).get(name) != size:
            return refuse(f"{f}: {got} bytes on disk, {(rec.get('files') or {}).get(name)} in record.json, {size} from n {n} and nnz {nnz}")
    rowptr = np.fromfile(dump / "A_rowptr.int32", "<i4")
    col = np.fromfile(dump / "A_col.int32", "<i4")
    val = np.fromfile(dump / "A_val.float64", "<f8")
    b = np.fromfile(dump / "b.float64", "<f8")
    x = np.fromfile(dump / "x.float64", "<f8")
    if rowptr[0] != 0 or rowptr[-1] != nnz or np.any(np.diff(rowptr) < 0) or (nnz and (col.min() < 0 or col.max() >= n)):
        return refuse(f"{dump}: not a CSR of n {n}, nnz {nnz} (rowptr ends {rowptr[0]}, {rowptr[-1]}; columns {col.min()}..{col.max()})")
    Ap, Ai, Ax = csc(rowptr, col, val)
    prefix = Path(prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    for e, arr, dt in ((".Ap", Ap, "<i4"), (".Ai", Ai, "<i4"), (".Ax", Ax, "<f8"), (".b", b, "<f8"), (".x", x, "<f8")):
        np.ascontiguousarray(arr, dt).tofile(str(prefix) + e)
    Path(str(prefix) + ".json").write_text(json.dumps(dict(rec, converted_from=str(dump)), indent=1) + "\n")
    # the converted system, as the October reader will see it
    Ap2, Ai2 = np.fromfile(str(prefix) + ".Ap", "<i4"), np.fromfile(str(prefix) + ".Ai", "<i4")
    Ax2, b2, x2 = (np.fromfile(str(prefix) + e, "<f8") for e in (".Ax", ".b", ".x"))
    if len(Ap2) != n + 1 or len(Ai2) != nnz or len(Ax2) != nnz or Ap2[-1] != nnz:
        return refuse(f"{prefix}: written CSC has {len(Ap2)} column pointers and {len(Ai2)} entries, wanted {n + 1} and {nnz}", prefix)
    rN, bN = norms_from_csc(Ap2, Ai2, Ax2, x2, b2)
    dr = abs(rN - rec["rNorm"]) / rec["rNorm"] if rec["rNorm"] > 0 else abs(rN)
    db = abs(bN - rec["bNorm"]) / rec["bNorm"] if rec["bNorm"] > 0 else abs(bN)
    line = (f"{dump.name} -> {prefix.name}: n {n} nnz {nnz}; ||Ax-b|| {rN:.17g} against record.json {rec['rNorm']:.17g} (rel {dr:.3g}); "
            f"||b|| {bN:.17g} against {rec['bNorm']:.17g} (rel {db:.3g}); linRes {rN / bN if bN > 0 else rN:.6g}")
    if not (dr <= REL and db <= REL):
        return refuse(f"the converted system's residual is not record.json's to {REL:g}: {line}", prefix)
    print(f"CONVERTED {line}", flush=True)
    return 0


def self_test():
    import tempfile
    rng = np.random.default_rng(47)
    n = 400
    rows = [np.unique(np.r_[k, rng.choice(n, 8, replace=False)]) for k in range(n)]   # sorted columns, the diagonal in each row
    rowptr = np.r_[0, np.cumsum([len(r) for r in rows])].astype(np.int32)
    col = np.concatenate(rows).astype(np.int32)
    val = rng.standard_normal(len(col))
    val[col == np.repeat(np.arange(n), np.diff(rowptr))] += 8.0
    x = rng.standard_normal(n)
    b = np.add.reduceat(val * x[col], rowptr[:-1]) + 1e-11 * rng.standard_normal(n)   # a residual far from zero, as a real solve leaves
    r2 = b2 = 0.0                                   # record.json's rNorm and bNorm, by the kernel's own loop
    for k in range(n):
        s = -b[k]
        for j in range(rowptr[k], rowptr[k + 1]):
            s += val[j] * x[col[j]]
        r2 += s * s
        b2 += b[k] * b[k]
    fails = []

    def dump_at(root, rowptr=rowptr, col=col, val=val, rNorm=float(np.sqrt(r2))):
        d = Path(root)
        d.mkdir(parents=True, exist_ok=True)
        files = {}
        for name, arr, dt in (("A_rowptr.int32", rowptr, "<i4"), ("A_col.int32", col, "<i4"), ("A_val.float64", val, "<f8"),
                              ("b.float64", b, "<f8"), ("x.float64", x, "<f8")):
            np.ascontiguousarray(arr, dt).tofile(d / name)
            files[name] = (d / name).stat().st_size
        (d / "record.json").write_text(json.dumps({"n": n, "nnz": int(rowptr[-1]), "index": "int32", "value": "float64",
                                                   "endianness": "little", "files": files, "rNorm": rNorm, "bNorm": float(np.sqrt(b2))}))
        return d

    def expect(label, code, want, prefix=None):
        ok = code == want and (want == 0 or prefix is None or not Path(str(prefix) + ".Ap").exists())
        print(f"  {'ok  ' if ok else 'FAIL'} {label}: exit {code} (wanted {want})")
        if not ok:
            fails.append(label)

    with tempfile.TemporaryDirectory(prefix="s47-convert-") as tmp:
        t = Path(tmp)
        expect("real form converts and its residual matches", convert(dump_at(t / "good"), t / "out" / "call1"), 0)
        try:                                         # the reference CSC: scipy's tocsc where scipy is installed, else a lexsort by (column, row)
            import scipy.sparse as sp
            ref = sp.csr_matrix((val, col, rowptr), shape=(n, n)).tocsc()
            ref, who = (ref.indptr, ref.indices, ref.data), "scipy's tocsc"
        except ImportError:
            r_of = np.repeat(np.arange(n), np.diff(rowptr))
            o = np.lexsort((r_of, col))
            ref, who = (np.r_[0, np.cumsum(np.bincount(col, minlength=n))], r_of[o], val[o]), "a lexsort by (column, row) (no scipy here)"
        same = all(np.array_equal(np.fromfile(t / "out" / ("call1" + e), dt), r) for e, dt, r in zip((".Ap", ".Ai", ".Ax"), ("<i4", "<i4", "<f8"), ref))
        print(f"  {'ok  ' if same else 'FAIL'} the CSC equals {who} (indptr, indices, data, bitwise)")
        if not same:
            fails.append("csc != reference")
        rec = json.loads((t / "out" / "call1.json").read_text())
        if rec.get("n") != n:
            fails.append("json n")
        # negatives: each must be refused and leave no capture behind
        expect("a transposition (the CSR handed on as the CSC) is refused", convert(dump_at(t / "good"), t / "o2" / "c", csc=lambda p, c, v: (p, c, v)), 1, t / "o2" / "c")
        expect("record.json's rNorm off by 1e-9 relative is refused", convert(dump_at(t / "off", rNorm=float(np.sqrt(r2)) * (1 + 1e-9)), t / "o3" / "c"), 1, t / "o3" / "c")
        bad = val.copy()
        bad[len(bad) // 2] *= 1 + 1e-6
        expect("one matrix value moved by 1e-6 relative is refused", convert(dump_at(t / "val", val=bad, rNorm=float(np.sqrt(r2))), t / "o4" / "c"), 1, t / "o4" / "c")
        d = dump_at(t / "cut")
        (d / "A_val.float64").write_bytes((d / "A_val.float64").read_bytes()[:-8])
        expect("a truncated A_val.float64 is refused", convert(d, t / "o5" / "c"), 1)
    # n = 473750 (S46_B's n) with log-uniform rows over the logged span 1.6e-18..4.4e-10 (report 20 finding 1): np.sum's pairwise
    # order moves the norm by ~1e-13 here; the sequential sum must equal the kernel's loop bitwise (rel == 0)
    N = 473750
    lu = lambda: np.exp(rng.uniform(np.log(1.6e-18), np.log(4.4e-10), N))
    vb, bb = lu() * rng.choice([-1.0, 1.0], N), lu()
    r2 = b2 = 0.0
    for v, bk in zip(vb.tolist(), bb.tolist()):        # a diagonal A, x = 1: s = -b_k + A_kk x_k
        s = -bk
        s += v * 1.0
        r2 += s * s
        b2 += bk * bk
    rN, bN = norms_from_csc(np.arange(N + 1, dtype=np.int32), np.arange(N, dtype=np.int32), vb, np.ones(N), bb)
    sp_ = -bb + vb
    seen = abs(float(np.sqrt(np.sum(sp_ * sp_))) - float(np.sqrt(r2))) / float(np.sqrt(r2))
    ok = rN == float(np.sqrt(r2)) and bN == float(np.sqrt(b2)) and seen > 0
    print(f"  {'ok  ' if ok else 'FAIL'} n {N} log-uniform rows: rel {abs(rN - np.sqrt(r2)) / np.sqrt(r2):.3g} and {abs(bN - np.sqrt(b2)) / np.sqrt(b2):.3g} (wanted 0); np.sum would be off by {seen:.3g}")
    if not ok:
        fails.append("log-uniform n 473750 not bitwise")
    print("convert_dump self-test:", "PASS" if not fails else f"FAIL {fails}")
    return 0 if not fails else 1


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        sys.exit(self_test())
    if len(sys.argv) != 3:
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    sys.exit(convert(sys.argv[1], sys.argv[2]))
