#!/usr/bin/env python3
"""
Instrumented reference implementation of Algorithms 2-4 of
  Duan, Mao, Shu, Yin: "A Faster Directed Single-Source Shortest Path Algorithm"
  (ICALP 2026, LIPIcs.ICALP.2026.81)

Purpose: check the *logic* of the recursion (which vertices are settled where,
what the queues hold), not its speed.  The partial-sorting structure D of
Lemma 6 is replaced by a dict with the same interface semantics
(Insert keeps the smaller value, Merge, Pull returns the <= M smallest plus a
separating bound).

Variants (flags of Sim):
  fix_delete : F1  after a child returns U_i, delete U_i from the parent's D
  fix_empty  : F2  if D is empty when the main loop ends, set B' <- B
  fix_base   : F3  base case returns B' = min value left in D (or B)
With all three off, the code follows the printed pseudocode.

With check=True every call is verified against ground-truth distances:
entry conditions E0-E3, loop invariants A-C, exit guarantees X1-X5 (see REPAIR.md).
"""
import heapq
import random
import sys
from collections import defaultdict

INF = float("inf")
TOP = (INF, INF)  # the bound "infinity"


# ----------------------------------------------------------------------------
# graphs and ground truth
# ----------------------------------------------------------------------------
def gen_graph(n, deg, rng, wmode="loguniform"):
    """Union of `deg` random permutations (in/out degree exactly deg);
    the first one is a single n-cycle so everything is reachable from 0."""
    out = [[] for _ in range(n)]

    def weight():
        if wmode == "loguniform":
            return int(10 ** rng.uniform(3, 12)) + rng.randrange(1000)
        return rng.randrange(1, 10 ** 9)

    perm = list(range(n))
    rng.shuffle(perm)
    for i in range(n):
        out[perm[i]].append((perm[(i + 1) % n], weight()))
    for _ in range(deg - 1):
        tgt = list(range(n))
        rng.shuffle(tgt)
        for u in range(n):
            if tgt[u] != u:
                out[u].append((tgt[u], weight()))
    for u in range(n):  # no parallel edges, so (u,v) identifies an edge
        best = {}
        for v, w in out[u]:
            if v not in best or w < best[v]:
                best[v] = w
        out[u] = sorted(best.items())
    return out


def dijkstra(out, s):
    n = len(out)
    dis = [INF] * n
    pred = [None] * n
    dis[s] = 0
    pq = [(0, s)]
    order = []
    done = [False] * n
    while pq:
        du, u = heapq.heappop(pq)
        if done[u]:
            continue
        done[u] = True
        order.append(u)
        for v, w in out[u]:
            if du + w < dis[v]:
                dis[v] = du + w
                pred[v] = u
                heapq.heappush(pq, (dis[v], v))
    return dis, pred, order


# ----------------------------------------------------------------------------
# stand-in for the data structure of Lemma 6
# ----------------------------------------------------------------------------
class DS:
    def __init__(self, M, B):
        self.M = M
        self.B = B
        self.val = {}

    def __len__(self):
        return len(self.val)

    def insert(self, key, value):
        old = self.val.get(key)
        if old is None or value < old:
            self.val[key] = value

    def merge(self, other):
        for k, v in other.val.items():
            self.insert(k, v)

    def delete(self, key):
        return self.val.pop(key, None) is not None

    def minval(self):
        return min(self.val.values())

    def pull(self):
        items = sorted(self.val.items(), key=lambda kv: kv[1])
        take = items[: self.M]
        sep = items[self.M][1] if len(items) > self.M else self.B
        for k, _ in take:
            del self.val[k]
        return [k for k, _ in take], sep


class InvariantError(AssertionError):
    pass


class Sim:
    def __init__(self, out, s, k, M, Ulim, base_lim, top_level,
                 fix_delete=True, fix_empty=True, fix_base=True,
                 check=True, op_budget=None, trace=False):
        self.out = out
        self.n = len(out)
        self.s = s
        self.k = k
        self.M = M              # function l -> M
        self.Ulim = Ulim        # function l -> size threshold of the main loop
        self.base_lim = base_lim
        self.top_level = top_level
        self.fix_delete = fix_delete
        self.fix_empty = fix_empty
        self.fix_base = fix_base
        self.check = check
        self.op_budget = op_budget
        self.d = [INF] * self.n
        self.d[s] = 0
        self.dis, self.pred, self.order = dijkstra(out, s)
        # instrumentation
        self.settle_count = [0] * self.n
        self.settled = [False] * self.n
        self.stat = defaultdict(int)
        self.edge_ins24 = defaultdict(int)
        self.edge_ins37 = defaultdict(int)
        self.edge_ins8 = defaultdict(int)
        self.q_full = defaultdict(int)
        self.violations = defaultdict(int)
        self.log = []
        self.trace = trace
        self.ops = 0

    # -- helpers -------------------------------------------------------------
    def lab(self, v):
        return (self.d[v], v)

    def tlab(self, v):
        return (self.dis[v], v)

    def complete(self, v):
        return self.d[v] == self.dis[v]

    def tick(self, c=1):
        self.ops += c
        if self.op_budget is not None and self.ops > self.op_budget:
            raise RuntimeError("operation budget exceeded")

    def relax(self, u, v, w, B):
        nd = self.d[u] + w
        self.tick()
        if nd <= self.d[v] and (nd, v) < B:
            self.d[v] = nd
            return True
        return False

    def fail(self, name, msg=""):
        if self.check:
            raise InvariantError(f"{name}: {msg}")
        self.violations[name] += 1

    def settle(self, v):
        self.settle_count[v] += 1
        self.settled[v] = True
        if not self.complete(v):
            self.fail("settled-incomplete", f"v={v}")
        if self.settle_count[v] > 1:
            self.fail("settled-twice", f"v={v}")

    def utilde(self, B, S):
        """U~(B,S): dis(v) < B and the shortest path of v visits S."""
        Sset = set(S)
        anc = [False] * self.n
        res = set()
        for v in self.order:
            p = self.pred[v]
            anc[v] = (v in Sset) or (p is not None and anc[p])
            if anc[v] and self.tlab(v) < B:
                res.add(v)
        return res

    def has_anc(self, pred_fn):
        """mark[v] = pred_fn(v) holds for v or some vertex on its shortest path."""
        mark = [False] * self.n
        for v in self.order:
            p = self.pred[v]
            mark[v] = pred_fn(v) or (p is not None and mark[p])
        return mark

    # -- checks ----------------------------------------------------------------
    def check_entry(self, B, S, l):
        Ut = self.utilde(B, S)
        Sset = set(S)
        for x in S:
            if not self.lab(x) < B:
                self.fail("E0", f"d[x]>=B x={x}")
        mark = self.has_anc(lambda v: v in Sset and self.complete(v))
        for v in Ut:
            if not mark[v]:
                self.fail("E1", f"no complete S vertex on sp of {v}")
            if self.settled[v]:
                self.fail("E2", f"target contains settled vertex {v}")
        for v in range(self.n):
            if self.tlab(v) < B and v not in Ut and not self.complete(v):
                self.fail("E3", f"incomplete vertex {v} below B outside target")
        return Ut

    def check_exit(self, B, S, l, Ut, Bp, U, D):
        Uset = set(U)
        if len(Uset) != len(U):
            self.fail("X1", "duplicates in U")
        want = {v for v in Ut if self.tlab(v) < Bp}
        if Uset != want:
            self.fail("X1", f"U != U~(B',S): extra={sorted(Uset - want)[:5]} "
                            f"missing={sorted(want - Uset)[:5]} level={l}")
        for v in U:
            if not self.complete(v):
                self.fail("X1", f"incomplete vertex {v} in U")
        if not Bp <= B:
            self.fail("X1", "B' > B")
        for x, val in D.val.items():
            if not (Bp <= val < B):
                self.fail("X2", f"value of {x} outside [B',B) level={l}")
            if x in Uset:
                self.fail("X2", f"settled vertex {x} in D")
            if val < self.lab(x):
                self.fail("X2", "stored value below label")
            if x not in Ut:
                self.fail("X2", f"D holds vertex {x} outside target")
        mark = self.has_anc(lambda v: D.val.get(v) == self.tlab(v))
        for v in Ut - Uset:
            if not mark[v]:
                self.fail("X3", f"no true-valued witness in D for {v} level={l}")
        for x in S:
            if x not in Uset and D.val.get(x) != self.lab(x):
                self.fail("X5", f"S\\U vertex {x} not in D under its label")
        if (len(D) == 0) != (Bp == B):
            self.fail("XZ", f"D empty <-> B'=B violated level={l} |D|={len(D)}")
        if Bp < B and l > 0 and len(U) <= self.Ulim(l):
            self.fail("Xsize", f"partial execution with small U level={l}")
        if Bp < B and l == 0 and len(U) <= self.base_lim:
            self.fail("Xsize", "partial base case with small U")

    def check_loop(self, B, UtP, Bp, Uset, D, P, piv):
        want = {v for v in UtP if self.tlab(v) < Bp}
        if Uset != want:
            self.fail("A", f"U != U~_P below B': extra={sorted(Uset - want)[:5]} "
                           f"missing={sorted(want - Uset)[:5]}")
        for x, val in D.val.items():
            if x not in UtP or x in Uset:
                self.fail("B", f"D holds {x} outside U~_P \\ U")
            if not (Bp <= val < B) or val < self.lab(x):
                self.fail("B", f"bad stored value for {x}")
        pivval = {}
        for j, Pj in enumerate(P):
            if Pj:
                if piv[j] not in Pj or piv[j] not in D.val:
                    self.fail("B", f"pivot of group {j} not in P_j and D")
                    continue
                for y in Pj:
                    pivval[y] = D.val[piv[j]]

        def wit(y):
            if D.val.get(y) == self.tlab(y):
                return True
            return y in pivval and self.complete(y) and pivval[y] <= self.tlab(y)

        mark = self.has_anc(wit)
        for v in UtP - Uset:
            if not mark[v]:
                self.fail("C", f"no true-valued witness for {v}")

    # -- Algorithm 2 -------------------------------------------------------------
    def find_pivots(self, B, S):
        k = self.k
        inF = {}
        Fadj = []
        W = set()
        Q = []
        for x in S:
            if x in inF:
                continue
            K = {x: None}
            inH = {x}
            H = [(self.d[x], x)]
            extracted = set()
            hit = None
            while inH and len(K) < k and hit is None:
                du, u = heapq.heappop(H)
                if u not in inH or du != self.d[u]:
                    continue
                inH.discard(u)
                extracted.add(u)
                self.stat["fp_extract"] += 1
                for v, w in self.out[u]:
                    if self.relax(u, v, w, B):
                        assert v not in extracted
                        K[v] = u
                        if v in inF:
                            hit = inF[v]
                            break
                        inH.add(v)
                        heapq.heappush(H, (self.d[v], v))
            if hit is not None:
                tid = hit
            elif len(K) >= k:
                tid = len(Fadj)
                Fadj.append(defaultdict(set))
            else:
                W.update(K)
                Q.append(x)
                continue
            adj = Fadj[tid]
            for c, par in K.items():
                if c not in inF:
                    inF[c] = tid
                    adj[c]
                if par is not None:
                    adj[c].add(par)
                    adj[par].add(c)
        # partition every tree into edge-disjoint subtrees of size [k,3k) (Alg. 5)
        groups = []
        gadj = []
        for adj in Fadj:
            for g in self.partition(adj, k):
                groups.append(g)
                gadj.append(adj)
        Qset = set(Q)
        owner = {}
        P = [set() for _ in groups]
        Sset = set(S)
        for j, g in enumerate(groups):
            for x in g:
                if x in Sset and x not in Qset and x not in owner:
                    owner[x] = j
                    P[j].add(x)
        if self.check:
            for x in S:
                assert x in Qset or x in owner
        return P, owner, Q, W, set(inF), groups, gadj

    @staticmethod
    def partition(adj, s):
        root = next(iter(adj))
        reported = []
        parent = {root: None}
        acc = {root: {root}}
        stack = [(root, iter(adj[root]))]
        while stack:
            r, it = stack[-1]
            advanced = False
            for c in it:
                if c == parent[r]:
                    continue
                parent[c] = r
                acc[c] = {c}
                stack.append((c, iter(adj[c])))
                advanced = True
                break
            if advanced:
                continue
            stack.pop()
            if stack:
                par = stack[-1][0]
                acc[par] |= acc.pop(r)
                if len(acc[par]) >= s:
                    reported.append(acc[par])
                    acc[par] = {par}
        rest = acc[root]
        if reported:
            reported[-1] = reported[-1] | rest
        else:
            reported.append(rest)
        return reported

    # -- Algorithm 4 -------------------------------------------------------------
    def base(self, B, S):
        D = DS(1, B)
        for x in S:
            D.insert(x, self.lab(x))
            self.stat["ins_base_init"] += 1
        U = []
        Bp = B
        while len(D) > 0 and len(U) <= self.base_lim:
            (u,), Bp = D.pull()
            U.append(u)
            self.settle(u)
            for v, w in self.out[u]:
                if self.relax(u, v, w, B):
                    D.insert(v, self.lab(v))
                    self.edge_ins8[(u, v)] += 1
                    self.stat["ins_base"] += 1
        if self.fix_base:
            Bp = D.minval() if len(D) else B
        elif len(D) and D.minval() < Bp:
            self.violations["base-case B' above a queued value"] += 1
        return Bp, U, D

    # -- Algorithm 3 -------------------------------------------------------------
    def bmssp(self, B, S, l):
        self.stat["calls"] += 1
        Ut = self.check_entry(B, S, l) if self.check else None
        if self.trace:
            self.log.append(("call", l, B, sorted((self.d[x], x) for x in S)))
        if l == 0:
            Bp, U, D = self.base(B, S)
        else:
            Bp, U, D = self.main(B, S, l)
        if self.trace:
            self.log.append(("return", l, Bp, [(self.d[u], u) for u in U],
                             sorted((val[0], x) for x, val in D.val.items())))
        if self.check:
            self.check_exit(B, S, l, Ut, Bp, U, D)
        return Bp, U, D

    def main(self, B, S, l):
        d = self.d
        D = DS(self.M(l), B)
        P, owner, Q, W, Fverts, groups, gadj = self.find_pivots(B, S)
        Pini = [x for Pj in P for x in Pj]
        self.stat["pivot_groups"] += len(P)
        if self.check:
            Ut = self.utilde(B, S)
            UtP = self.utilde(B, Pini)
            assert W <= Ut and Fverts <= Ut, "FindPivots left the target"
            for v in Ut - UtP:
                assert v in W and self.complete(v)
        piv = [None] * len(P)
        for j, Pj in enumerate(P):
            if Pj:
                piv[j] = min(Pj, key=self.lab)
                D.insert(piv[j], self.lab(piv[j]))
                self.stat["ins7"] += 1
        Bp = min((self.lab(p) for p in piv if p is not None), default=B)
        U = []
        Uset = set()
        resel = 0
        gcount = [0] * len(P)
        part = {}
        it = 0
        if self.check:
            self.check_loop(B, UtP, Bp, Uset, D, P, piv)
        while len(U) <= self.Ulim(l) and len(D) > 0:
            S0, Bi = D.pull()
            self.stat["pulled"] += len(S0)
            Si = list(S0)
            inSi = set(S0)  # Line 13 is a set union: a group member may also
            for x in S0:    # have been pulled on its own (inserted at Line 24)
                j = owner.get(x)
                if j is not None and piv[j] == x and x in P[j]:
                    self.stat["scan13"] += 1
                    for v in P[j]:
                        if v not in inSi and self.lab(v) < Bi:
                            inSi.add(v)
                            Si.append(v)
            Bpi, Ui, Di = self.bmssp(Bi, Si, l - 1)
            it += 1
            if self.check:
                if len(Di) and len(D) and not max(Di.val.values()) < D.minval():
                    self.fail("merge-precondition")
                if Bpi == Bi and not set(Si) <= set(Ui):
                    self.fail("T3", "full child did not settle all of S_i")
                if len(set(Si)) != len(Si):
                    self.fail("S_i", "duplicate in S_i")
            for u in Ui:
                part.setdefault(u, it)
            if self.trace:
                self.log.append(("parent-queue-before-merge", l,
                                 sorted((val[0], x) for x, val in D.val.items())))
            D.merge(Di)
            dup = [u for u in Ui if u in Uset]
            if dup:
                self.fail("siblings-overlap", f"{dup[:5]}")
            if self.fix_delete:
                for u in Ui:
                    if D.delete(u):
                        self.stat["stale_deleted"] += 1
            else:
                self.stat["stale_left"] += sum(1 for u in Ui if u in D.val)
            J = set()
            for u in Ui:
                j = owner.get(u)
                if j is not None and u in P[j]:
                    P[j].discard(u)
                    if piv[j] == u and P[j]:
                        J.add(j)
            for u in Ui:
                for v, w in self.out[u]:
                    if self.relax(u, v, w, B) and (d[u] + w, v) >= Bi:
                        D.insert(v, self.lab(v))
                        self.edge_ins24[(u, v)] += 1
                        self.stat["ins24"] += 1
                        j = owner.get(v)
                        if (j is not None and v in P[j] and j not in J
                                and d[piv[j]] > d[v]):
                            piv[j] = v
            for j in J:
                if P[j]:
                    piv[j] = min(P[j], key=self.lab)
                    D.insert(piv[j], self.lab(piv[j]))
                    self.stat["ins29"] += 1
                    resel += 1
                    gcount[j] += 1
            Bp = Bpi
            for u in Ui:
                if u not in Uset:
                    Uset.add(u)
                    U.append(u)
            if self.check:
                self.check_loop(B, UtP, Bp, Uset, D, P, piv)
        if len(D) == 0 and Bp < B:
            self.stat["empty_queue_with_Bp_below_B"] += 1
            if self.fix_empty:
                Bp = B
        for x in S:
            if Bp <= self.lab(x) < B:
                D.insert(x, self.lab(x))
                self.stat["ins33"] += 1
        Wp = [x for x in W if x not in Uset and self.lab(x) < Bp]
        for u in Wp:
            self.settle(u)
            for v, w in self.out[u]:
                if self.relax(u, v, w, B) and (d[u] + w, v) >= Bp:
                    D.insert(v, self.lab(v))
                    self.edge_ins37[(u, v)] += 1
                    self.stat["ins37"] += 1
        U.extend(Wp)
        full = (Bp == B)
        if full and self.check:
            # T_{5,full}: the g_j old pivots of group j lie in g_j different U_i,
            # so the tree F_j has >= g_j - 1 edges joining different parts of U.
            for u in Wp:
                part[u] = "W"
            for j, g in enumerate(groups):
                cross = 0
                for a in g:
                    for b in gadj[j][a]:
                        if b in g and a < b and part[a] != part[b]:
                            cross += 1
                if gcount[j] > 1 + cross:
                    self.fail("T5full", f"group {j}: {gcount[j]} re-selections, "
                                        f"{cross} cross edges")
        if full:
            for q in Q:
                self.q_full[q] += 1
            self.stat["resel_full"] += resel
            self.stat["p_full"] += len(P)
        else:
            self.stat["resel_partial"] += resel
            if resel > len(S):
                self.fail("T5par", "more re-selections than |S| in partial call")
        return Bp, U, D

    # -- driver ------------------------------------------------------------------
    def run(self):
        Bp, U, D = self.bmssp(TOP, [self.s], self.top_level)
        res = {
            "correct": self.d == self.dis,
            "top_full": Bp == TOP and len(D) == 0,
            "resettled_vertices": sum(1 for c in self.settle_count if c > 1),
            "extra_settles": sum(c - 1 for c in self.settle_count if c > 1),
            "never_settled": sum(1 for c in self.settle_count if c == 0),
            "max_edge_ins24": max(self.edge_ins24.values(), default=0),
            "max_edge_ins37": max(self.edge_ins37.values(), default=0),
            "max_edge_ins8": max(self.edge_ins8.values(), default=0),
            "ops": self.ops,
        }
        indeg = [0] * self.n
        for u in range(self.n):
            for v, _ in self.out[u]:
                indeg[v] += 1
        res["q_full_excess"] = max(
            (c - indeg[v] - 1 for v, c in self.q_full.items()), default=-1)
        m = sum(len(a) for a in self.out)
        res["resel_full_minus_budget"] = (
            self.stat["resel_full"] - self.stat["p_full"] - m)
        return res


def paper_params(t, n):
    """Thresholds exactly as in the paper for a given t."""
    import math
    k = max(1, math.ceil(t / math.log2(t))) if t > 1 else 1
    L = max(1, math.ceil(math.log2(max(2, n)) / t))
    return dict(k=k, M=lambda l: t * 2 ** ((l - 1) * t),
                Ulim=lambda l: t ** 3 * 2 ** (l * t),
                base_lim=t ** 3, top_level=L)


def tiny_params(rng, n):
    """Deliberately small thresholds so that partial executions, pivots and
    multi-level recursion all occur on small graphs."""
    g = rng.choice([2, 3, 4])
    m0 = rng.choice([1, 2, 3])
    u0 = rng.choice([1, 2, 4, 8])
    base_lim = rng.choice([1, 2, 3, 5])
    k = rng.choice([1, 2, 3, 4, 6])
    L = 1
    while u0 * g ** L < n:
        L += 1
    return dict(k=k, M=lambda l: m0 * g ** (l - 1),
                Ulim=lambda l: u0 * g ** l,
                base_lim=base_lim, top_level=L), (g, m0, u0, base_lim, k, L)


if __name__ == "__main__":
    rng = random.Random(1)
    out = gen_graph(200, 3, rng)
    par, desc = tiny_params(rng, 200)
    sim = Sim(out, 0, **par)
    print(desc, sim.run(), dict(sim.stat))
