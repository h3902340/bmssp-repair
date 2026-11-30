#!/usr/bin/env python3
"""Run the printed pseudocode and the repaired one on many random instances."""
import random
import sys
from collections import Counter

from bmssp_sim import Sim, InvariantError, gen_graph, tiny_params, paper_params

VARIANTS = {
    "printed":        dict(fix_delete=False, fix_empty=False, fix_base=False),
    "only F3 (base)": dict(fix_delete=False, fix_empty=False, fix_base=True),
    "F1+F3, no F2":   dict(fix_delete=True,  fix_empty=False, fix_base=True),
    "F1+F2, no F3":   dict(fix_delete=True,  fix_empty=True,  fix_base=False),
    "repaired":       dict(fix_delete=True,  fix_empty=True,  fix_base=True),
}


def instance(seed, paper_t=None):
    rng = random.Random(seed)
    n = rng.choice([12, 30, 60, 120, 250, 500])
    deg = rng.choice([2, 3, 4])
    out = gen_graph(n, deg, rng, rng.choice(["loguniform", "uniform"]))
    if paper_t is None:
        par, _ = tiny_params(rng, n)
    else:
        par = paper_params(paper_t, n)
    return out, par


def strict(trials, flags, paper_t=None):
    """All invariants asserted.  Returns (#instances passing, first failures)."""
    ok, fails = 0, Counter()
    for seed in range(trials):
        out, par = instance(seed, paper_t)
        sim = Sim(out, 0, check=True, op_budget=5_000_000, **par, **flags)
        try:
            r = sim.run()
            good = (r["correct"] and r["top_full"] and r["never_settled"] == 0
                    and r["max_edge_ins24"] <= 1 and r["max_edge_ins37"] <= 1
                    and r["max_edge_ins8"] <= 1 and r["q_full_excess"] <= 0
                    and r["resel_full_minus_budget"] <= 0)
            if good:
                ok += 1
            else:
                fails["counter bound"] += 1
        except InvariantError as e:
            fails[str(e).split(":")[0]] += 1
        except RuntimeError:
            fails["op budget"] += 1
    return ok, fails


def loose(trials, flags, paper_t=None):
    """No assertions; just measure what goes wrong."""
    agg = Counter()
    for seed in range(trials):
        out, par = instance(seed, paper_t)
        sim = Sim(out, 0, check=False, op_budget=5_000_000, **par, **flags)
        ref = Sim(out, 0, check=False, **par)   # repaired run, for the work ratio
        rr = ref.run()
        try:
            r = sim.run()
        except RuntimeError:
            agg["runs hitting op budget"] += 1
            continue
        agg["runs"] += 1
        agg["wrong distances"] += (not r["correct"])
        agg["runs with a vertex settled twice"] += r["resettled_vertices"] > 0
        agg["extra settles"] += r["extra_settles"]
        agg["vertices"] += sim.n
        agg["runs with sibling overlap"] += sim.violations["siblings-overlap"] > 0
        agg["runs with base-case B' too large"] += \
            sim.violations["base-case B' above a queued value"] > 0
        agg["runs with an edge inserted twice (Obs. 7)"] += r["max_edge_ins24"] > 1
        agg["runs with empty queue but B'<B"] += \
            sim.stat["empty_queue_with_Bp_below_B"] > 0
        agg["relaxations"] += r["ops"]
        agg["relaxations (repaired)"] += rr["ops"]
    return agg


if __name__ == "__main__":
    T = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    print(f"=== strict mode: every entry/loop/exit invariant asserted ({T} instances, tiny thresholds)")
    for name, flags in VARIANTS.items():
        ok, fails = strict(T, flags)
        print(f"{name:16s} pass {ok:4d}/{T}   first failing check: {dict(fails)}")
    for t in (2, 3):
        ok, fails = strict(T // 4, VARIANTS["repaired"], paper_t=t)
        print(f"repaired, paper thresholds t={t}: pass {ok}/{T // 4} {dict(fails)}")
    print(f"\n=== loose mode: what the printed pseudocode actually does ({T} instances)")
    for name in ("printed", "only F3 (base)", "repaired"):
        agg = loose(T, VARIANTS[name])
        print(f"--- {name}")
        for key, val in agg.items():
            print(f"    {key:45s} {val}")
