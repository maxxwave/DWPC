# Task-independent reservoir metrics from an RC_multi run driven by a random input
# (file made with make_random_input.py). Reads Signal_multi_dw.out (first half of the
# sequence) and Valid_Signal_multi_dw.out (second half) in the run directory.
#
#  memory capacity  MC = sum_k r^2(k), k = 1..kmax, where r^2(k) is the squared correlation
#                   between u(n-k) and its linear reconstruction from the reservoir state at n
#                   (ridge readout fitted on the first half, evaluated on the second half)
#  kernel rank      KR = number of singular values of the centred state matrix above
#                   tol * (largest singular value)
#  effective dim.   participation ratio (sum s^2)^2 / sum s^4 of the singular values
#
# Usage: python3 rc_metrics.py RUN_DIR [kmax] [tol]   -> prints "MC KR Deff Nfeatures"
import sys, numpy as np

def load(path):
    d = np.loadtxt(path)
    return d[:, 1], d[:, 2:]          # input u, reservoir states (all wires and nodes)

def ridge(X, y, lam):
    X1 = np.hstack([np.ones((X.shape[0], 1)), X])
    A = X1.T @ X1 + lam * np.eye(X1.shape[1])
    return np.linalg.solve(A, X1.T @ y)

def predict(X, w):
    return np.hstack([np.ones((X.shape[0], 1)), X]) @ w

def memory_capacity(utr, Str, ute, Ste, kmax, lam=1e-6):
    mc, curve = 0.0, []
    for k in range(1, kmax + 1):
        w = ridge(Str[k:], utr[:-k], lam)
        p = predict(Ste[k:], w)
        r = np.corrcoef(p, ute[:-k])[0, 1]
        r2 = 0.0 if np.isnan(r) else r * r
        curve.append(r2); mc += r2
    return mc, curve

if __name__ == "__main__":
    run = sys.argv[1]
    kmax = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-3
    utr, Str = load(run + "/Signal_multi_dw.out")
    ute, Ste = load(run + "/Valid_Signal_multi_dw.out")
    mc, curve = memory_capacity(utr, Str, ute, Ste, kmax)
    s = np.linalg.svd(Str - Str.mean(axis=0), compute_uv=False)
    kr = int(np.sum(s > tol * s[0]))
    deff = (s**2).sum()**2 / (s**4).sum()
    np.savetxt(run + "/memory_curve.data", np.column_stack([np.arange(1, kmax + 1), curve]),
               header="delay_k\tr2", fmt="%d\t%.6f")
    print("%.4f\t%d\t%.3f\t%d" % (mc, kr, deff, Str.shape[1]))
