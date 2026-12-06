"""rt12 (red team on report 11): independent checks on the REAL captured matrices. Own code; does not import rt10/na11.
usage: python -I rt12_check.py <realmat_dir> <na11_state_root> <proxy_state_dir> <part>...   parts: order dom solve time sub
PREDICTED (written before running):
  order: p-row classifier margin > 10x; cell graph = structured nx*ny grid, offsets only +-1, +-nx; analyst rowvar p == mine.
  solve: ILU(2) true linRes at rt10-eq 1e-12 ~ 1e-13..1e-12; linResScaled (row abs-sum, kernel 1535-1562) ~ 1e-13..1e-12,
         so the kernel's stale-redo pair (1e-11, 1e-13) needs ~5-15 more its than 1e-12; error vs stored x ~1e-11 (U/Vs), p ~1e-11.
  raw (no equilibration) ILU(2): 1.5-3x more its or stall.  GMRES(30): 1.3-2x more its than GMRES(100).
  dom: proxy U rows less diagonally dominant than real (median ratio lower by >2x) -- would explain 1085 vs 82 its.
  time: ILU(2) setup 0.3 s + 82 its x 14 ms = 1.4 s; two-pass (1e-6 then warm to 1e-12) 90-140 its total.
  sub: half-length principal submatrix its within 0.8-1.0x of full (ILU on mass-dominated block, weak length dependence)."""
import sys, time, json, resource
import numpy as np, scipy.sparse as sp
import petsc4py; petsc4py.init(sys.argv[:1]); from petsc4py import PETSc
SRC, NA11, PROXY = sys.argv[1:4]; PARTS = sys.argv[4:]
out = lambda **k: print(json.dumps(k), flush=True)
rss = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20

def load(c):
    n = json.load(open(f'{SRC}/{c}.json'))['n']
    A = sp.csc_matrix((np.fromfile(f'{SRC}/{c}.Ax'), np.fromfile(f'{SRC}/{c}.Ai', np.int32),
                       np.fromfile(f'{SRC}/{c}.Ap', np.int32)), shape=(n, n)).tocsr()
    b, x = np.fromfile(f'{SRC}/{c}.b'), np.fromfile(f'{SRC}/{c}.x'); assert len(b) == n == len(x)
    A.sort_indices(); return A, b, x

def classify(A):
    """p rows: |a_ii| < row max (Rhie-Chow p-p diagonal). Returns mask and the margin between classes."""
    aA = abs(A); rmax = np.asarray(aA.max(1).todense()).ravel(); d = abs(A.diagonal()); q = d / rmax
    P = q < 1.0; return P, float(q[P].max()), float(q[~P].min())

def kernel_norms(A, b, x):
    r = b - A @ x; ra = np.asarray(abs(A).sum(1)).ravel()   # kernel residualNorms / scaledResidualNorms
    return float(np.linalg.norm(r) / np.linalg.norm(b)), float(np.linalg.norm(r / ra) / np.linalg.norm(b / ra))

def pmat(M):
    M = M.tocsr(); M.sort_indices()
    return PETSc.Mat().createAIJ(size=M.shape, csr=(M.indptr.astype(PETSc.IntType), M.indices.astype(PETSc.IntType), M.data))
def vec(a): v = PETSc.Vec().createSeq(len(a)); v.setArray(np.ascontiguousarray(a, float)); return v

def equil(A, b, on=True):
    if not on: n = A.shape[0]; return A, b, np.ones(n), np.ones(n)
    Dr = 1 / np.asarray(abs(A).max(1).todense()).ravel(); A1 = sp.diags(Dr) @ A
    Dc = 1 / np.asarray(abs(A1).max(0).todense()).ravel(); return (A1 @ sp.diags(Dc)).tocsr(), Dr * b, Dr, Dc

def ksp_ilu(As, levels=2, restart=100):
    k = PETSc.KSP().create(); k.setOperators(pmat(As)); k.setType('gmres'); k.setGMRESRestart(restart)
    pc = k.getPC(); pc.setType('ilu'); pc.setFactorLevels(levels)
    k.setPCSide(PETSc.PC.Side.RIGHT); k.setNormType(PETSc.KSP.NormType.UNPRECONDITIONED); return k

if 'order' in PARTS:
    for c in ('call1', 'call100'):
        A, b, x = load(c); n = A.shape[0]; P, qp, qv = classify(A); pr = np.flatnonzero(P)
        gaps = np.diff(np.r_[-1, pr]); cell = np.repeat(np.arange(len(pr)), gaps); N = len(pr)
        C = sp.csr_matrix((np.ones(A.nnz), (cell[A.tocoo().row], cell[A.tocoo().col])), shape=(N, N)).tocoo()
        off = C.col - C.row; off = off[off != 0]; uo, co = np.unique(np.abs(off), return_counts=True)
        top = uo[np.argsort(-co)][:4].tolist(); nx = int(max(o for o in top if o > 1))
        Cb = sp.csr_matrix((np.ones(len(C.row)), (C.row, C.col)), shape=(N, N)); Cb.setdiag(0); Cb.eliminate_zeros()
        dg = np.diff(Cb.indptr); grid_ok = bool(set(uo.tolist()) <= {1, nx}) and N % nx == 0
        # intra-cell pattern of the 5-row cells: entry (a,b) counted if row a couples to column b of the same cell
        five = np.flatnonzero(gaps == 5); start = pr[five] - 4; pat = np.zeros((5, 5), int)
        for a_ in range(5):
            for b_ in range(5): pat[a_, b_] = int(np.count_nonzero(np.asarray(A[start + a_, start + b_]).ravel()))
        rv = np.fromfile(f'{NA11}/{c}/rowvar.bin', np.int32); same = bool(np.array_equal(rv == 4, P)) if len(rv) == n else None
        out(part='order', call=c, n=n, N=N, gaps=np.unique(gaps).tolist(), last_is_p=bool(P[-1]), n5=int(len(five)),
            margin_p_max_q=qp, margin_v_min_q=qv, offsets_top=top, offsets_all=uo.tolist(), nx=nx, ny=N / nx, grid_ok=grid_ok,
            deg_hist=np.bincount(dg).tolist(), expect_deg_hist={'2': 4, '3': 2 * (nx - 2 + N // nx - 2), '4': (nx - 2) * (N // nx - 2)},
            pat5_over_n5=(pat / max(len(five), 1)).round(3).tolist(), analyst_rowvar_p_equal=same)

if 'dom' in PARTS:
    def dom(A, mask):
        aA = abs(A).tocsr(); d = abs(A.diagonal()); s = np.asarray(aA.sum(1)).ravel() - d; q = (d / s)[mask]
        return [float(np.percentile(q, p)) for p in (10, 50, 90)]
    A, b, x = load('call1'); P, _, _ = classify(A)
    out(part='dom', mat='real call1', U_Vs_rows_diag_over_offsum_p10_50_90=dom(A, ~P), p_rows=dom(A, P))
    p_ = np.fromfile(f'{PROXY}/A_p.bin', np.int32); Ap = sp.csr_matrix((np.fromfile(f'{PROXY}/A_x.bin'), np.fromfile(f'{PROXY}/A_i.bin', np.int32), p_),
                                                                     shape=(len(p_) - 1,) * 2); rvp = np.fromfile(f'{PROXY}/rowvar.bin', np.int32)
    out(part='dom', mat='proxy A0', U_Vs_rows_diag_over_offsum_p10_50_90=dom(Ap, rvp != 4), p_rows=dom(Ap, rvp == 4),
        classifier_agrees_with_rowvar=bool(np.array_equal(classify(Ap)[0], rvp == 4)))

def run_monitored(A, b, xref, P, VS, eq=True, restart=100, maxit=300, tag=''):
    As, bs, Dr, Dc = equil(A, b, eq); k = ksp_ilu(As, 2, restart); k.setTolerances(rtol=1e-14, atol=0.0, divtol=1e10, max_it=maxit)
    ra = np.asarray(abs(A).sum(1)).ravel(); nb, nbs, nbr = np.linalg.norm(b), np.linalg.norm(b / ra), np.linalg.norm(Dr * b)
    nbe = np.linalg.norm(bs); H = []; U = ~P & ~VS
    def mon(ksp, it, rn):
        x = Dc * ksp.buildSolution().getArray(); r = b - A @ x; e = np.abs(x - xref)
        H.append((it, rn / nbe, np.linalg.norm(Dr * r) / nbr, np.linalg.norm(r) / nb, np.linalg.norm(r / ra) / nbs,
                  e[U].max() / np.abs(xref[U]).max(), e[VS].max() / np.abs(xref[VS]).max() if VS.any() else 0.0,
                  e[P].max() / np.abs(xref[P]).max()))
    k.setMonitor(mon); y = vec(np.zeros(len(b))); k.solve(vec(bs), y); h = np.array(H)
    if h.ndim < 2 or len(h) < 2: out(part="solve", tag=tag, reason=int(k.getConvergedReason()), its=int(k.getIterationNumber()), nhist=len(H)); return
    first = lambda m: int(h[np.flatnonzero(m)[0], 0]) if m.any() else None
    row = lambda i: dict(zip(('it', 'est', 'eqTrue', 'linRes', 'linResScaled', 'errU', 'errVs', 'errP'), h[i].tolist()))
    out(part='solve', tag=tag, reason=int(k.getConvergedReason()), its=int(k.getIterationNumber()),
        it_est_1e12=first(h[:, 1] <= 1e-12), it_eqTrue_1e12=first(h[:, 2] <= 1e-12),
        it_linRes_1e10_G6=first(h[:, 3] <= 1e-10), it_kernel_redo_pair=first((h[:, 3] <= 1e-11) & (h[:, 4] <= 1e-13)),
        it_linResScaled_1e13=first(h[:, 4] <= 1e-13), max_true_over_est=float((h[1:, 2] / h[1:, 1]).max()),
        at_est_1e12=row(np.flatnonzero(h[:, 1] <= 1e-12)[0]) if (h[:, 1] <= 1e-12).any() else None, final=row(-1),
        min_linResScaled=float(h[:, 4].min()), min_eqTrue=float(h[:, 2].min()))
    k.destroy()

if 'solve' in PARTS:
    for c in ('call1', 'call100'):
        A, b, x = load(c); P, _, _ = classify(A); rv = np.fromfile(f'{NA11}/{c}/rowvar.bin', np.int32); VS = (rv == 2) | (rv == 3)
        out(part='ref', call=c, stored_x_linRes_linResScaled=kernel_norms(A, b, x))
        run_monitored(A, b, x, P, VS, tag=f'{c} ilu2 eq gmres100')
        if c == 'call1':
            run_monitored(A, b, x, P, VS, eq=False, maxit=400, tag='call1 ilu2 RAW gmres100')
            run_monitored(A, b, x, P, VS, restart=30, maxit=600, tag='call1 ilu2 eq gmres30')

if 'time' in PARTS:   # same process, one thread; best of 3; equilibration counted (the solver would pay it every step)
    for c in ('call1', 'call100'):
        A, b, x = load(c); best = None
        for rep in range(3):
            t = time.perf_counter(); As, bs, Dr, Dc = equil(A, b); te = time.perf_counter() - t
            k = ksp_ilu(As); t = time.perf_counter(); k.setUp(); ts = time.perf_counter() - t
            T = []; k.setMonitor(lambda ksp, it, rn: T.append((it, rn, time.perf_counter())))
            k.setTolerances(rtol=1e-12, atol=0.0, max_it=400); t0 = time.perf_counter(); y = vec(np.zeros(len(b))); k.solve(vec(bs), y)
            t1 = time.perf_counter() - t0; its1 = k.getIterationNumber()
            # two-pass: loose 1e-6 from zero, then warm to ||r|| <= 1e-12 ||bs|| (same b: optimistic for the second pass)
            (getattr(k, "monitorCancel", None) or getattr(k, "cancelMonitor"))()
            k.setTolerances(rtol=1e-6, atol=0.0, max_it=400); y2 = vec(np.zeros(len(b))); t0 = time.perf_counter(); k.solve(vec(bs), y2)
            tl = time.perf_counter() - t0; il = k.getIterationNumber()
            k.setInitialGuessNonzero(True); k.setTolerances(rtol=1e-30, atol=1e-12 * np.linalg.norm(bs), max_it=400)
            t0 = time.perf_counter(); k.solve(vec(bs), y2); tt = time.perf_counter() - t0; it2 = k.getIterationNumber(); k.setInitialGuessNonzero(False)
            r = dict(equil=te, setup=ts, solve1e12=t1, its1e12=its1, loose=tl, its_loose=il, tight=tt, its_tight=it2,
                     ms_per_it=1e3 * t1 / max(its1, 1))
            best = r if best is None else {kk: min(best[kk], r[kk]) for kk in r}; k.destroy()
        out(part='time', call=c, **best, one_solve_s=best['equil'] + best['setup'] + best['solve1e12'],
            two_pass_s=best['equil'] + best['setup'] + best['loose'] + best['tight'], maxrssMB=rss())

if 'sub' in PARTS:   # growth with domain size at fixed h: principal submatrices on cell blocks (homogeneous Dirichlet cut)
    A, b, x = load('call1'); P, _, _ = classify(A); pr = np.flatnonzero(P); cell = np.repeat(np.arange(len(pr)), np.diff(np.r_[-1, pr]))
    N = len(pr); nx = 448 if N % 448 == 0 else None; ny = N // nx; ci, cj = cell % nx, cell // nx
    for lab, m in (('full', np.ones(len(b), bool)), ('half i<224', ci < nx // 2), ('quarter i<112', ci < nx // 4), ('half j<35', cj < ny // 2)):
        idx = np.flatnonzero(m); As_, bs_, _, _ = equil(A[idx][:, idx], b[idx]); k = ksp_ilu(As_); k.setTolerances(rtol=1e-12, atol=0.0, max_it=600)
        y = vec(np.zeros(len(idx))); k.solve(vec(bs_), y); out(part='sub', block=lab, n=int(len(idx)), its1e12=int(k.getIterationNumber()), reason=int(k.getConvergedReason())); k.destroy()

if 'dom2' in PARTS:   # scale-free version: diagonal over off-diagonal abs sum within the U-U block only (same-class columns)
    def dom2(A, rv):
        Uc = rv < 2; B = A[Uc][:, Uc].tocsr(); d = abs(B.diagonal()); s = np.asarray(abs(B).sum(1)).ravel() - d; q = d / s
        return [float(np.percentile(q, p)) for p in (10, 50, 90)]
    A, b, x = load('call1'); out(part='dom2', mat='real call1', UU_diag_over_offsum_p10_50_90=dom2(A, np.fromfile(f'{NA11}/call1/rowvar.bin', np.int32)))
    p_ = np.fromfile(f'{PROXY}/A_p.bin', np.int32); Ap = sp.csr_matrix((np.fromfile(f'{PROXY}/A_x.bin'), np.fromfile(f'{PROXY}/A_i.bin', np.int32), p_), shape=(len(p_) - 1,) * 2)
    out(part='dom2', mat='proxy A0', UU_diag_over_offsum_p10_50_90=dom2(Ap, np.fromfile(f'{PROXY}/rowvar.bin', np.int32)))
