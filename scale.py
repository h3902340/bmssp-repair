"""How bad is re-settlement in the printed pseudocode, and does it grow with depth?"""
import random
from collections import Counter
from bmssp_sim import Sim, gen_graph

def params(g, L, base_lim=1, k=2, m0=1, u0=1):
    return dict(k=k, M=lambda l: m0 * g ** (l - 1), Ulim=lambda l: u0 * g ** l,
                base_lim=base_lim, top_level=L)

print("g  L    n  | printed: max settles/vertex, extra settles/n, max ins of one edge, relax ratio vs repaired")
for g in (2, 3):
    for L in range(2, 11):
        n = g ** L
        if n > 6000: break
        worst = Counter()
        for seed in range(6):
            rng = random.Random(seed)
            out = gen_graph(n, 3, rng)
            pr = Sim(out, 0, check=False, fix_delete=False, fix_empty=False, fix_base=True, **params(g, L))
            r = pr.run()
            rp = Sim(out, 0, check=False, **params(g, L)).run()
            assert r["correct"] and rp["correct"] and rp["extra_settles"] == 0
            worst["maxsettle"] = max(worst["maxsettle"], max(pr.settle_count))
            worst["extra"] += r["extra_settles"]
            worst["edge"] = max(worst["edge"], r["max_edge_ins24"])
            worst["ops"] += r["ops"]; worst["ops_rep"] += rp["ops"]
        print(f"{g}  {L:2d} {n:5d}  | {worst['maxsettle']:3d}   {worst['extra']/(6*n):.3f}   {worst['edge']:3d}   {worst['ops']/worst['ops_rep']:.2f}")
