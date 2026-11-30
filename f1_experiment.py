#!/usr/bin/env python3
"""Measure how often the printed BMSSP pseudocode finishes a vertex more than once.

Runs three variants of Algorithm 3 on the same random sparse graphs, with the
paper's own thresholds:

  printed      Algorithms 3 and 4 exactly as printed (no fixes)
  no F1        printed + F2 + F3, i.e. only the missing deletion (F1) is absent
  repaired     printed + F1 + F2 + F3

t is computed from the paper's formula t = ceil(sqrt(log n * log log n / delta))
(p. 19, logs base 2), once with delta = 3 (the smallest value Section 2.1 allows)
and once with the paper's literal delta = 1/4 * min(m/n, log log n), which is
below 3 on these graphs.

Usage:  python3 f1_experiment.py [seeds] [n1,n2,...]
Writes a Markdown table to results/f1_experiment.md.
"""
import math
import os
import random
import sys
import time
from collections import Counter, defaultdict

from bmssp_sim import Sim, gen_graph, paper_params

VARIANTS = {
    "printed":  dict(fix_delete=False, fix_empty=False, fix_base=False),
    "no F1":    dict(fix_delete=False, fix_empty=True,  fix_base=True),
    "repaired": dict(fix_delete=True,  fix_empty=True,  fix_base=True),
}
DEG = 3  # each vertex has 3 outgoing and 3 incoming edges, so m is about 3n


class Recorder(Sim):
    """Sim that also records the U returned by every recursive call."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.calls, self.stack = [], []

    def bmssp(self, B, S, l):
        cid = len(self.calls)
        parent = self.stack[-1] if self.stack else None
        self.calls.append(None)
        self.stack.append(cid)
        Bp, U, D = super().bmssp(B, S, l)
        self.stack.pop()
        self.calls[cid] = (l, parent, set(U))
        return Bp, U, D

    def same_call_overlap(self):
        """Vertices that appear in the U_i of two children of the same call."""
        kids = defaultdict(list)
        for l, p, U in self.calls:
            if p is not None:
                kids[p].append(U)
        rep = 0
        for Us in kids.values():
            cnt = Counter(v for U in Us for v in U)
            rep += sum(1 for c in cnt.values() if c > 1)
        return rep


def paper_t(n, m, literal_delta):
    L = math.log2(n)
    LL = math.log2(L)
    delta = 0.25 * min(m / n, LL)
    if not literal_delta:
        delta = max(3.0, delta)
    return math.ceil(math.sqrt(L * LL / delta)), delta


def main():
    seeds = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    sizes = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [10000, 20000]
    rows = []
    for n in sizes:
        for literal in (False, True):
            agg = {v: Counter() for v in VARIANTS}
            maxfin = {v: 0 for v in VARIANTS}
            m_total = 0
            t = None
            for seed in range(seeds):
                rng = random.Random(1000 + seed)
                out = gen_graph(n, DEG, rng)
                m = sum(len(a) for a in out)
                m_total += m
                t, delta = paper_t(n, m, literal)
                par = paper_params(t, n)
                for name, flags in VARIANTS.items():
                    sim = Recorder(out, 0, check=False, op_budget=10 ** 9, **flags, **par)
                    r = sim.run()
                    a = agg[name]
                    a["runs"] += 1
                    a["correct"] += r["correct"]
                    a["runs_with_repeats"] += r["extra_settles"] > 0
                    a["extra"] += r["extra_settles"]
                    a["revisited_vertices"] += r["resettled_vertices"]
                    a["overlap"] += sim.same_call_overlap()
                    a["ops"] += r["ops"]
                    maxfin[name] = max(maxfin[name], max(sim.settle_count))
                print(f"n={n} t={t} seed={seed} done", flush=True)
            for name in VARIANTS:
                a = agg[name]
                rows.append(dict(
                    n=n, m=round(m_total / seeds), t=t, delta=("literal 0.75" if literal else "3"),
                    variant=name, runs=a["runs"], correct=a["correct"],
                    runs_with_repeats=a["runs_with_repeats"],
                    extra_per_run=a["extra"] / a["runs"],
                    revisited_per_run=a["revisited_vertices"] / a["runs"],
                    overlap_per_run=a["overlap"] / a["runs"],
                    max_finishes=maxfin[name],
                    work_ratio=a["ops"] / agg["repaired"]["ops"],
                ))

    os.makedirs("results", exist_ok=True)
    lines = [
        "| n | m (avg) | t | δ | variant | correct distances | runs with a vertex finished twice | extra finishes per run | distinct vertices finished more than once, per run | vertices in two Uᵢ of one call, per run | most times one vertex was finished | work vs repaired |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        lines.append(
            f"| {r['n']:,} | {r['m']:,} | {r['t']} | {r['delta']} | {r['variant']} | "
            f"{r['correct']}/{r['runs']} | {r['runs_with_repeats']}/{r['runs']} | "
            f"{r['extra_per_run']:,.0f} | {r['revisited_per_run']:,.0f} | {r['overlap_per_run']:,.0f} | "
            f"{r['max_finishes']} | {r['work_ratio']:.2f}× |")
    table = "\n".join(lines)
    with open("results/f1_experiment.md", "w") as f:
        f.write(f"# F1 experiment ({seeds} random graphs per row, generated {time.strftime('%Y-%m-%d')})\n\n")
        f.write("Command: `python3 f1_experiment.py " + " ".join(sys.argv[1:]) + "`\n\n")
        f.write(table + "\n")
    print(table)


if __name__ == "__main__":
    main()
