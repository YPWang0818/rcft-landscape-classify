#!/usr/bin/env python3
"""A synthetic PMP sized like a rank-22 RH window at the top rung, as a voa-sdpb request stream.

usage: big_pmp.py [--vars 352] [--blocks 1430] [--degree 32] [--shm-bytes N] > request.jsonl

Feasible by construction: the constraint polynomials are p_0(x) + sum_i y_i p_i(x) with p_0 strictly
positive on x >= 0, so y = 0 is feasible; the objective is a small random vector and the problem is
normalized on the first variable. The point is memory and shared-memory sizing, not the optimum, so
the request caps the iterations.
"""
import argparse
import json
import random

ap = argparse.ArgumentParser()
ap.add_argument("--vars", type=int, default=352)
ap.add_argument("--blocks", type=int, default=1430)
ap.add_argument("--degree", type=int, default=32)
ap.add_argument("--iterations", type=int, default=12)
ap.add_argument("--shm-bytes", type=int, default=0)
ap.add_argument("--seed", type=int, default=1)
a = ap.parse_args()
rng = random.Random(a.seed)
n = a.vars
mats = []
for b in range(a.blocks):
    deg = rng.randint(1, a.degree)
    polys = [[str(rng.randint(1, 9)) for _ in range(deg)] + ["1"]]          # p_0 > 0 on x >= 0
    for i in range(n):
        polys.append([str(rng.randint(-3, 3)) for _ in range(rng.randint(1, deg + 1))])
    mats.append({"dim": 1, "polynomials": [[polys]],
                 "prefactor": {"constant": "1", "base": "0.36787944117144232159552377016146086744581113103176", "poles": []}})
pmp = {"objective": ["0"] + [str(rng.randint(-2, 2)) for _ in range(n)],
       "normalization": ["1"] + ["0"] * n, "matrices": mats}
opts = {"max_iterations": a.iterations, "duality_gap_threshold": "1e-30"}
if a.shm_bytes:
    opts["max_shared_memory_bytes"] = a.shm_bytes
print(json.dumps({"op": "hello"}))
print(json.dumps({"op": "solve", "id": 1, "pmp": pmp, "options": opts}))
print(json.dumps({"op": "quit"}))
