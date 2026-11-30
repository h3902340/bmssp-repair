"""Take a random failing instance and shrink it (delta debugging) to a small
counterexample where the printed pseudocode settles a vertex twice."""
import random
from bmssp_sim import Sim, gen_graph

PAR = dict(k=1, M=lambda l: 1, Ulim=lambda l: 1 * 2 ** l, base_lim=1, top_level=2)
PRINTED = dict(fix_delete=False, fix_empty=False, fix_base=True)

def build(n, E):
    out = [[] for _ in range(n)]
    for u, v, w in E: out[u].append((v, w))
    return out

def fails(n, E):
    out = build(n, E)
    # every vertex reachable from 0 (paper's assumption)
    seen = {0}; st = [0]
    while st:
        u = st.pop()
        for v, _ in out[u]:
            if v not in seen: seen.add(v); st.append(v)
    if len(seen) != n: return False
    s = Sim(out, 0, check=False, **PAR, **PRINTED)
    try: r = s.run()
    except Exception: return False
    return r["extra_settles"] > 0

def relabel(n, E, drop):
    keep = [v for v in range(n) if v != drop]
    idx = {v: i for i, v in enumerate(keep)}
    return n - 1, [(idx[u], idx[v], w) for u, v, w in E if u != drop and v != drop]

start = None
for seed in range(2000):
    rng = random.Random(seed)
    n = 30
    out = gen_graph(n, 2, rng)
    E = [(u, v, w) for u in range(n) for v, w in out[u]]
    if fails(n, E): start = (n, E); break
n, E = start
changed = True
while changed:
    changed = False
    for v in range(n - 1, 0, -1):          # drop vertices
        n2, E2 = relabel(n, E, v)
        if fails(n2, E2): n, E, changed = n2, E2, True; break
    if changed: continue
    for i in range(len(E)):                # drop edges
        E2 = E[:i] + E[i + 1:]
        if fails(n, E2): E, changed = E2, True; break
    if changed: continue
    # simplify weights: replace each weight by its rank among the weights
    ws = sorted(set(w for _, _, w in E))
    E2 = [(u, v, ws.index(w) + 1) for u, v, w in E]
    if E2 != E and fails(n, E2): E, changed = E2, True; continue
    for i in range(len(E)):                # lower weights one by one
        u, v, w = E[i]
        for w2 in range(1, w):
            E2 = E[:i] + [(u, v, w2)] + E[i + 1:]
            if fails(n, E2): E, changed = E2, True; break
        if changed: break

print("n =", n, "edges:", E)
for name, fl in (("printed", PRINTED), ("repaired", {})):
    s = Sim(build(n, E), 0, check=False, trace=True, **PAR, **fl); r = s.run()
    print(f"\n=== {name}: dis={s.dis}  settle counts={s.settle_count}  correct={r['correct']}")
    for e in s.log: print("  ", e)
