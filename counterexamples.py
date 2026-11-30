"""Hand-checkable counterexamples for the printed pseudocode (Algorithms 3 and 4).
Vertex names: s=0, a=2, b=3, c=1 in example 1."""
from bmssp_sim import Sim, InvariantError

def build(n, E):
    out = [[] for _ in range(n)]
    for u, v, w in E: out[u].append((v, w))
    return out

def run(n, E, par, label, **flags):
    s = Sim(build(n, E), 0, check=False, **par, **flags)
    r = s.run()
    st = Sim(build(n, E), 0, check=True, **par, **flags)
    try: st.run(); verdict = "all invariants hold"
    except InvariantError as e: verdict = f"violates {e}"
    print(f"  {label:28s} settle counts={s.settle_count} top B'={'inf' if r['top_full'] else 'finite'}  -> {verdict}")

print("Example 1: stale parent-queue entry (needs F1; F1 alone then needs F2)")
E1 = [(0, 2, 1), (0, 3, 1), (2, 1, 2), (3, 1, 1)]
P1 = dict(k=1, M=lambda l: 1, Ulim=lambda l: 2 ** l, base_lim=1, top_level=2)
run(4, E1, P1, "printed (no fixes)", fix_delete=False, fix_empty=False, fix_base=False)
run(4, E1, P1, "F1 only", fix_delete=True, fix_empty=False, fix_base=False)
run(4, E1, P1, "F1+F2", fix_delete=True, fix_empty=True, fix_base=False)
run(4, E1, P1, "F1+F2+F3", fix_delete=True, fix_empty=True, fix_base=True)

print("Example 2: base case returns a B' above a value it just inserted (needs F3)")
# s=0 -> a=1 (1), s -> b=2 (5), a -> c=3 (1); base case stops after settling 2 vertices
E2 = [(0, 1, 1), (0, 2, 5), (1, 3, 1)]
P2 = dict(k=1, M=lambda l: 1, Ulim=lambda l: 100, base_lim=1, top_level=0)
run(4, E2, P2, "printed (no fixes)", fix_delete=False, fix_empty=False, fix_base=False)
run(4, E2, P2, "F3", fix_delete=False, fix_empty=False, fix_base=True)
s = Sim(build(4, E2), 0, check=False, fix_base=False, **P2)
Bp, U, D = s.base((float('inf'), float('inf')), [0])
print(f"  printed base case returns B'={Bp}, U={U}, D={D.val}  (c=3 has dis 2 < B' but is not in U)")
