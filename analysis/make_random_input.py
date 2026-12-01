# Random input sequence for task-independent metrics (memory capacity, kernel rank).
# Writes two columns (u, 0) in the format read by RC_multi (file= key in rc_input).
# Usage: python3 make_random_input.py N SEED > random_input
import sys, numpy as np
N, seed = int(sys.argv[1]), int(sys.argv[2])
u = np.random.default_rng(seed).uniform(-1.0, 1.0, N)
for v in u:
    print("%.12f\t0" % v)
