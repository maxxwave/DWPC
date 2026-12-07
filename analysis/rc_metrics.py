# Task-independent reservoir metrics from an RC_multi run driven by the input of
# make_random_input.py (washout W, KR block, GR block; see that script).
# Reads Signal_multi_dw.out and Valid_Signal_multi_dw.out (first and second half of the run).
#
#  memory capacity      MC = sum_k r^2(k), k = 1..kmax: r^2(k) is the squared correlation between
#                       u(n-k) and its linear reconstruction from the state at n, on the KR block
#                       (i.i.d. input); ridge readout fitted on its first half, tested on its second
#  kernel rank          KR: states at the end of the NSEQ sequences of the KR block form a matrix
#                       (NSEQ x features); it is divided by its largest absolute entry and KR is the
#                       number of singular values above thr (0.1), as in Vidamour et al. (2022)
#  generalisation rank  GR: the same for the GR block (sequences that share their last 3 inputs)
#  effective dimension  Deff = (sum s^2)^2 / sum s^4 of the singular values of the centred KR matrix
#
# Usage: python3 rc_metrics.py RUN_DIR [NSEQ] [kmax] [thr]  -> prints "MC KR GR Deff Nfeatures"
import sys, numpy as np
W, M = 50, 10

def load(path):
    d = np.loadtxt(path)
    return d[:, 1], d[:, 2:]          # input u, reservoir states (all wires and nodes)

def ridge(X, y, lam):
    X1 = np.hstack([np.ones((X.shape[0], 1)), X])
    A = X1.T @ X1 + lam * np.eye(X1.shape[1])
    return np.linalg.solve(A, X1.T @ y)

def predict(X, w):
    return np.hstack([np.ones((X.shape[0], 1)), X]) @ w

def memory_capacity(u, S, kmax, lam=1e-6):
    h = len(u) // 2
    utr, Str, ute, Ste = u[:h], S[:h], u[h:], S[h:]
    mc, curve = 0.0, []
    for k in range(1, kmax + 1):
        w = ridge(Str[k:], utr[:-k], lam)
        p = predict(Ste[k:], w)
        r = np.corrcoef(p, ute[:-k])[0, 1]
        r2 = 0.0 if np.isnan(r) else r * r
        curve.append(r2); mc += r2
    return mc, curve

def rank(X, thr):
    s = np.linalg.svd(X / np.abs(X).max(), compute_uv=False)
    return int(np.sum(s > thr))

if __name__ == "__main__":
    run = sys.argv[1]
    nseq = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    kmax = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    thr = float(sys.argv[4]) if len(sys.argv) > 4 else 0.1
    u1, S1 = load(run + "/Signal_multi_dw.out")
    u2, S2 = load(run + "/Valid_Signal_multi_dw.out")
    u, S = np.concatenate([u1, u2]), np.vstack([S1, S2])
    assert len(u) == W + 2 * nseq * M, "input length %d does not match NSEQ = %d" % (len(u), nseq)
    kr_u, kr_S = u[W:W + nseq * M], S[W:W + nseq * M]
    gr_S = S[W + nseq * M:]
    ends = np.arange(M - 1, nseq * M, M)          # state after the last input of each sequence
    mc, curve = memory_capacity(kr_u, kr_S, kmax)
    KR, GR = rank(kr_S[ends], thr), rank(gr_S[ends], thr)
    s = np.linalg.svd(kr_S[ends] - kr_S[ends].mean(axis=0), compute_uv=False)
    deff = (s**2).sum()**2 / (s**4).sum()
    np.savetxt(run + "/memory_curve.data", np.column_stack([np.arange(1, kmax + 1), curve]),
               header="delay_k\tr2", fmt="%d\t%.6f")
    print("%.4f\t%d\t%d\t%.3f\t%d" % (mc, KR, GR, deff, S.shape[1]))
