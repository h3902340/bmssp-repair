"""Stress the repaired algorithm with every invariant asserted, on several graph families."""
import random, sys
from collections import Counter
from bmssp_sim import Sim, InvariantError, gen_graph, tiny_params, paper_params

def fam_random(n, rng):  return gen_graph(n, rng.choice([2, 3, 4]), rng)
def fam_small_w(n, rng):                     # many ties and zero weights
    out = gen_graph(n, rng.choice([2, 3]), rng)
    return [[(v, rng.choice([0, 0, 1, 2])) for v, _ in a] for a in out]
def fam_grid(n, rng):
    side = max(2, int(n ** 0.5)); n = side * side
    out = [[] for _ in range(n)]
    for r in range(side):
        for c in range(side):
            u = r * side + c
            for dr, dc in ((0, 1), (1, 0), (0, -1), (-1, 0)):
                rr, cc = r + dr, c + dc
                if 0 <= rr < side and 0 <= cc < side:
                    out[u].append((rr * side + cc, rng.choice([1, 1, 2, 3, 10])))
    return out
def fam_layered(n, rng):                     # layered DAG + back edges, lots of equal-length paths
    width = rng.choice([2, 3, 5]); out = [[] for _ in range(n)]
    for u in range(n):
        for d in range(1, width + 1):
            if u + d < n: out[u].append((u + d, d))
        if u > 0 and rng.random() < 0.3: out[u].append((rng.randrange(u), rng.randrange(5)))
    return out
def fam_path_heavy(n, rng):                  # long path plus random shortcuts
    out = [[(u + 1, 1)] if u + 1 < n else [] for u in range(n)]
    for _ in range(n):
        u, v = rng.randrange(n), rng.randrange(n)
        if u != v and v not in {x for x, _ in out[u]}: out[u].append((v, rng.randrange(1, 3 * n)))
    return out

FAMS = [fam_random, fam_small_w, fam_grid, fam_layered, fam_path_heavy]
T = int(sys.argv[1]) if len(sys.argv) > 1 else 300
res = Counter()
for seed in range(T):
    rng = random.Random(10_000 + seed)
    fam = FAMS[seed % len(FAMS)]
    out = fam(rng.choice([10, 40, 100, 300]), rng)
    n = len(out)
    # The paper breaks ties with 4-tuple labels (Sec. 2.3); the simulator compares plain
    # numbers, so make path lengths distinct while keeping the family's shape.
    prng = random.Random(seed)
    out = [[(v, w * 10**9 + prng.randrange(1, 10**6)) for v, w in a] for a in out]
    if seed % 3 == 0: par = paper_params(rng.choice([2, 3, 4]), n)
    else: par, _ = tiny_params(rng, n)
    for name, fl in (("printed", dict(fix_delete=False, fix_empty=False, fix_base=False)), ("repaired", {})):
        s = Sim(out, 0, check=(name == "repaired"), op_budget=5_000_000, **par, **fl)
        try:
            r = s.run()
            ok = (r["correct"] and r["top_full"] and r["never_settled"] == 0 and r["extra_settles"] == 0
                  and max(r["max_edge_ins24"], r["max_edge_ins37"], r["max_edge_ins8"]) <= 1
                  and r["q_full_excess"] <= 0)
            res[(name, fam.__name__, "ok" if ok else "bad")] += 1
            if name == "printed": res[(name, "wrong distances")] += not r["correct"]
        except RuntimeError:
            res[(name, fam.__name__, "op budget")] += 1
        except InvariantError as e:
            res[(name, fam.__name__, "FAIL " + str(e).split(":")[0])] += 1
for k in sorted(res): print(k, res[k])
