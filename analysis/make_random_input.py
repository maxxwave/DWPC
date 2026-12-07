# Random input for the task-independent metrics (memory capacity, kernel rank, generalisation rank),
# following the protocol of Vidamour et al., Nanotechnology 33, 485203 (2022), adapted to a
# reservoir that is not reset between sequences. Three blocks, one after the other:
#   1) washout: W = 50 i.i.d. inputs (discarded)
#   2) KR block: NSEQ sequences of M = 10 i.i.d. inputs (also used for the memory capacity)
#   3) GR block: NSEQ sequences of M = 10 inputs whose first M - NC are i.i.d. and whose last
#      NC = 3 are the same in every sequence
# All inputs are uniform in [-1, 1]. Total length W + 2*NSEQ*M (4050 for NSEQ = 200).
# Writes two columns (u, 0) in the format read by RC_multi (file= key in rc_input).
# Usage: python3 make_random_input.py NSEQ SEED > random_input
import sys, numpy as np
W, M, NC = 50, 10, 3
nseq, seed = int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(seed)
wash = rng.uniform(-1.0, 1.0, W)
kr = rng.uniform(-1.0, 1.0, nseq * M)
common = rng.uniform(-1.0, 1.0, NC)
gr = rng.uniform(-1.0, 1.0, (nseq, M))
gr[:, M - NC:] = common
for v in np.concatenate([wash, kr, gr.ravel()]):
    print("%.12f\t0" % v)
