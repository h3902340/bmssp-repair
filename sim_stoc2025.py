#!/usr/bin/env python3
"""Simulator of Algorithms 1-3 of Duan, Mao, Mao, Shu, Yin, "Breaking the Sorting
Barrier for Directed SSSP" (STOC 2025, arXiv 2504.17033v2), as printed.

fix_delete=True adds the line "for u in U_i: D.Delete(u)" after line 12.
Records every call's U so we can check Remark 3.8 (children's U_i disjoint).
k and t are the paper's: k = floor(log^(1/3) n), t = floor(log^(2/3) n), logs base 2.

Usage:  python3 sim_stoc2025.py [seeds] [n1,n2,...]
"""
import heapq
import math
import random
import sys
from collections import Counter, defaultdict

from bmssp_sim import gen_graph, dijkstra

INF = float("inf")


class D:
    def __init__(self, M, B):
        self.M, self.B, self.val = M, B, {}

    def insert(self, k, v):  # Lemma 3.3: keep the smaller value
        if k not in self.val or v < self.val[k]:
            self.val[k] = v

    def batch_prepend(self, L):
        for k, v in L:
            self.insert(k, v)

    def pull(self):
        items = sorted(self.val.items(), key=lambda kv: kv[1])
        take = items[: self.M]
        x = items[self.M][1] if len(items) > self.M else self.B
        for k, _ in take:
            del self.val[k]
        return x, [k for k, _ in take]


class Sim:
    def __init__(self, out, s, k, t, fix_delete=False):
        self.out, self.s, self.k, self.t = out, s, k, t
        self.fix = fix_delete
        n = len(out)
        self.d = [INF] * n
        self.d[s] = 0
        self.calls = []  # (level, parent id, U)
        self.stack = []
        self.relax = 0
        self.base_settle = Counter()

    def find_pivots(self, B, S):
        k, d, out = self.k, self.d, self.out
        W = set(S)
        prev = set(S)
        for _ in range(k):
            cur = set()
            for u in prev:
                for v, w in out[u]:
                    self.relax += 1
                    if d[u] + w <= d[v]:
                        d[v] = d[u] + w
                        if d[u] + w < B:
                            cur.add(v)
            W |= cur
            prev = cur
            if len(W) > k * len(S):
                return list(S), W
        # forest F on W
        ch = defaultdict(list)
        haspar = set()
        for u in W:
            for v, w in out[u]:
                if v in W and d[v] == d[u] + w:
                    ch[u].append(v)
                    haspar.add(v)
        P = []
        for u in S:
            if u in haspar:
                continue
            size, st, seen = 0, [u], {u}
            while st:
                x = st.pop()
                size += 1
                for y in ch[x]:
                    if y not in seen:
                        seen.add(y)
                        st.append(y)
            if size >= k:
                P.append(u)
        return P, W

    def base(self, B, S):
        (x,) = S
        d, k = self.d, self.k
        U0 = {x}
        H = [(d[x], x)]
        while H and len(U0) < k + 1:
            du, u = heapq.heappop(H)
            if du != d[u]:
                continue
            U0.add(u)
            for v, w in self.out[u]:
                self.relax += 1
                if d[u] + w <= d[v] and d[u] + w < B:
                    d[v] = d[u] + w
                    heapq.heappush(H, (d[v], v))
        if len(U0) <= k:
            return B, U0
        Bp = max(d[v] for v in U0)
        return Bp, {v for v in U0 if d[v] < Bp}

    def bmssp(self, l, B, S):
        cid = len(self.calls)
        self.calls.append(None)
        par = self.stack[-1] if self.stack else None
        self.stack.append(cid)
        if l == 0:
            Bp, U = self.base(B, S)
            for v in U:
                self.base_settle[v] += 1
        else:
            Bp, U = self.main(l, B, S)
        self.stack.pop()
        self.calls[cid] = (l, par, set(U))
        return Bp, U

    def main(self, l, B, S):
        d, k, t = self.d, self.k, self.t
        P, W = self.find_pivots(B, S)
        DD = D(2 ** ((l - 1) * t), B)
        for x in P:
            DD.insert(x, d[x])
        Bp_i = min((d[x] for x in P), default=B)
        U = set()
        while len(U) < k * 2 ** (l * t) and DD.val:
            Bi, Si = DD.pull()
            Bp_i, Ui = self.bmssp(l - 1, Bi, Si)
            U |= Ui
            if self.fix:
                for u in Ui:
                    DD.val.pop(u, None)
            K = []
            for u in Ui:
                for v, w in self.out[u]:
                    self.relax += 1
                    if d[u] + w <= d[v]:
                        d[v] = d[u] + w
                        if Bi <= d[v] < B:
                            DD.insert(v, d[v])
                        elif Bp_i <= d[v] < Bi:
                            K.append((v, d[v]))
            DD.batch_prepend(K + [(x, d[x]) for x in Si if Bp_i <= d[x] < Bi])
        Bp = B if not DD.val else min(Bp_i, B)  # step 5: empty D = successful
        U |= {x for x in W if d[x] < Bp}
        return Bp, U

    def run(self):
        n = len(self.out)
        L = math.ceil(math.log2(n) / self.t)
        self.bmssp(L, INF, [self.s])
        dis, _, _ = dijkstra(self.out, self.s)
        correct = all(abs(a - b) < 1e-6 or (a == b) for a, b in zip(self.d, dis))
        kids = defaultdict(list)
        for l, p, U in self.calls:
            if p is not None:
                kids[p].append(U)
        overlap = 0
        for Us in kids.values():
            c = Counter(v for U in Us for v in U)
            overlap += sum(1 for x in c.values() if x > 1)
        return dict(correct=correct, overlap=overlap,
                    extra=sum(c - 1 for c in self.base_settle.values() if c > 1),
                    multi=sum(1 for c in self.base_settle.values() if c > 1),
                    maxc=max(self.base_settle.values(), default=0),
                    relax=self.relax, calls=len(self.calls))


def paper_kt(n):
    L = math.log2(n)
    return max(1, int(L ** (1 / 3))), max(1, int(L ** (2 / 3)))


if __name__ == "__main__":
    seeds = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    sizes = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [10000, 20000]
    for n in sizes:
        k, t = paper_kt(n)
        for fix in (False, True):
            agg = Counter()
            mx = 0
            for seed in range(seeds):
                out = gen_graph(n, 3, random.Random(1000 + seed))
                r = Sim(out, 0, k, t, fix).run()
                for key in ("correct", "overlap", "extra", "multi", "relax"):
                    agg[key] += r[key]
                agg["bad"] += r["overlap"] > 0
                mx = max(mx, r["maxc"])
            print(f"n={n} k={k} t={t} {'F1  ' if fix else 'print'}: correct {agg['correct']}/{seeds}, "
                  f"runs with overlapping U_i {agg['bad']}/{seeds}, overlap/run {agg['overlap']/seeds:.0f}, "
                  f"extra base finishes/run {agg['extra']/seeds:.0f}, vertices >1/run {agg['multi']/seeds:.0f}, "
                  f"max {mx}, relax/run {agg['relax']/seeds:.0f}", flush=True)
