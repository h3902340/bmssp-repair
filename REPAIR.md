# Repairing the BMSSP recursion in Duan–Mao–Shu–Yin (ICALP 2026, paper 81)

*"A Faster Directed Single-Source Shortest Path Algorithm", LIPIcs.ICALP.2026.81.*
Line numbers refer to Algorithm 3 (p. 10) and Algorithm 4 (p. 19) of the ICALP version.

## Summary

* **Theorem 1 still holds**, provided Algorithms 3 and 4 get three small changes (F1–F3) and the proof of Lemma 9 is restated around one strengthened invariant.
* The printed pseudocode always returns **correct distances**: 0 wrong outputs in about 900 random runs. The **running-time proof** is what breaks. A vertex can be *settled* (put into some returned `U`) more than once. Then Observation 7 ("each edge enters Line 24 once") and the disjointness claim of Lemma 10 are false, and Lemma 11 depends on both.
* The repaired version passed every invariant below, checked after every iteration of every call. It also passed the bookkeeping checks used in Lemma 11: one insertion per edge, the T5,full re-selection budget, the Q-bound and the Merge precondition. This held on 400/400 random instances with small thresholds and 200/200 with the paper's thresholds (t = 2, 3). See [Evidence](#evidence).
* The repair does **not** change the asymptotic cost: F1 adds O(|U_i|) amortized time per child call, and F2 and F3 add O(1).
* **Prior report.** The same stale-pair problem in the STOC 2025 predecessor (arXiv:2504.17033, Algorithm 3, Remark 3.8) was reported by L. Castro, T. Clementino and R. de Freitas, arXiv:2511.03007 v2 (Dec 2025), section "Disjointness of Ui sets". Their fix, erasing a vertex from D once it is complete, is our F1, and they report that the original authors confirmed it. They patch the implementation but do not repair the proof. The journal version of the 2025 paper (JACM 73(6), article 36, Nov 2026, doi:10.1145/3849867) makes the same change: Algorithm 3 now calls D.Delete(v) for every v ∈ Uᵢ (Remark 3.6), its line 24 returns B′ = B when D is empty (our F2), and its correctness proof uses D_{i+1} ∩ Uᵢ = ∅. The arXiv (v2) and STOC versions are unchanged, and the ICALP 2026 paper still omits the deletion. In the 2025 paper the false step is in Lemma 3.7, proposition (b), and in Lemma 3.10, which use the current label d̂[v] where the stored value is meant. A simulator of the 2025 pseudocode with the paper's k and t ([`sim_stoc2025.py`](sim_stoc2025.py)) gave overlapping Uᵢ in 5/5 random runs at n = 20,000, and none with the deletion.

---

## 1. What exactly is wrong

### 1.1 The false step

The proof of Lemma 9 (p. 15, item 2, second bullet) says:

> "U_i is not in D, no need to remove: ∀u ∈ U_i, d[u] = dis(u) < B' ≤ d_B[D]."

This mixes up two different numbers:

* the **value** stored with x in its pair ⟨x, value⟩ in the parent's D (Lemma 6 calls the vertex x the *key* and this number the *value*), and
* its **current label** d[x].

During the child call `BMSSP(B_i, S_i, l−1)`, the child can lower the label of a vertex x that still sits in the parent's D with an old value ≥ B_i. The child may even settle x. The parent's D is never told, so x stays there with its stale value. Later, x is pulled again and settled a second time.

### 1.2 A 4-vertex counterexample (printed pseudocode, verbatim)

Vertices: s = 0, a = 2, b = 3, c = 1. Edges: s→a (1), s→b (1), a→c (2), b→c (1).
True distances: dis(a) = dis(b) = 1 and dis(c) = 2. Ties break by vertex id, so a < b.

Parameters chosen so the recursion has depth 2 (the paper's thresholds scaled down): k = 1, M = 1, base case stops when |U| > 1, level 1 stops when |U| > 2.

| step | what happens |
|---|---|
| L1 → L0 call on {s} | Dijkstra settles s and a. It inserts c with value **3** (via a) and b with value 1, then stops since \|U\| = 2. It returns B' = 1, U = {s, a}, D₀ = {b:1, c:3}. |
| L1 merges D₀ and pulls | It pulls S₂ = {b}, with separator B₂ = 3 (that is c's value). **c stays in L1's D with value 3.** |
| L1 → L0 call on {b}, bound 3 | It settles b, relaxes b→c (label of c drops to **2 < B₂**), then settles c. This is a full execution: U₂ = {b, c}. |
| back in L1 | \|U\| = 4 > 2, so this is a partial execution. L1 returns B' = 3 and **D = {c:3}, with c already settled**. Lemma 9(2), "dis(U) < B' ≤ d_B[D]", fails because d[c] = 2 < 3. |
| L2 merges and pulls {c} | It calls BMSSP on {c} and **settles c a second time**, relaxing all of c's out-edges again. |

Reproduce with `python3 counterexamples.py`.

On random graphs the printed code settles a vertex up to 4 times, and inserts one edge up to 4 times, at recursion depth 10. Both maxima grow with depth (`python3 scale.py`). The paper's argument gives no bound on this, and Observation 7, Lemma 10 (disjointness of the U_i) and T5,full all need it to be 1.

### 1.3 Two smaller, independent defects

* **Base case (Algorithm 4).** B' is the separator returned by the *last* Pull. Relaxing the edges of the vertex just pulled can insert a vertex below that separator. Example: s→a (1), s→b (5), a→c (1), with the base case stopping after 2 vertices. It returns B' = 5, U = {s, a}, but dis(c) = 2 < B' and c ∉ U, so the claim U = Ũ(B', S) is false. This breaks the U_i distance intervals used in Lemma 10.
* **Empty queue with B' < B.** Once F1 is in place, the loop can drain D completely while B' still equals some earlier B'_i < B. The call then reports a *partial* execution with a possibly small U. That contradicts Lemma 3's dichotomy, which T2, T5,par and T6 use. In the printed code this cannot happen: the stale pairs keep D non-empty. So F2 is only needed because of F1. It appears in the counterexample above once F1 is applied.

---

## 2. The repair (code)

**F1 (Algorithm 3, after Line 15).** Insert:
```
15a   forall u ∈ U_i do D.DELETE(u)          // remove stale pairs of vertices the child settled
```

**F2 (Algorithm 3, between Lines 30 and 31).** Insert:
```
30a   if D is empty then B' ← B
```

**F3 (Algorithm 4, before Line 9).** Replace the returned bound:
```
8a    B' ← (D non-empty ? min value in D : B)
```

**Delete in the data structure of Lemma 6.** The structure already keeps a table from each key to its list node, "to support O(1) membership inspection and deletion" (p. 21). DELETE unlinks that node in O(1) time. Add one normalization rule: if a block shrinks below M/6, join it with a neighbour, splitting the result if it is larger than M. That costs O(M + log(N/M)) = O(M). It happens only after Ω(M) deletions in that block since the block's last normalization, so it is O(1) amortized per deletion. With every block holding ≥ M/6 elements (except possibly the last block), PULL still touches O(1 + |S'|/M) blocks and stays O(|S'|). Every deleted pair was inserted earlier, so you can also charge the deletion to that insertion.

---

## 3. The repair (proof)

Notation: D stores key/value pairs (Lemma 6). The key is a vertex x; **val(x)** is the value stored with it, a copy of d[x] taken when the pair was inserted. **d[x]** is x's current label. "x ∈ D" means D holds a pair with key x. Labels only decrease, and Insert keeps the smaller value, so val(x) ≥ d[x] always. A **stale pair** is one with val(x) > d[x].
A vertex is **settled** when it is added to the returned U of some call: by the base case, by Line 30, or through W' at Line 38.
Ũ = Ũ(B, S), P_ini and Ũ_P = Ũ(B, P_ini) are as in the paper.

### 3.1 Strengthened entry condition for a call BMSSP(B, S, l)

* **E0.** d[x] < B for every x ∈ S.
* **E1.** ⟨∅, S⟩ is a frontier for Ũ. (This is the paper's condition.)
* **E2.** No vertex of Ũ has been settled yet.
* **E3.** Every vertex v ∉ Ũ with dis(v) < B is already complete.

**Consequence of E3 ("a call only touches its target").** Every valid relaxation Relax(u, v, B) made during the call, with u ∈ Ũ complete, has v ∈ Ũ. Here is why:
* If dis(v) ≥ B, then d[u] + w < B ≤ dis(v) is impossible.
* If dis(v) < B and v ∉ Ũ, then v is complete. A valid relaxation then needs equality of the 4-tuples, which forces u = pred(v), and that puts v ∈ Ũ.

The same argument applies to FindPivots.

For the top call (B = ∞, S = {s}), E0–E3 hold trivially.

### 3.2 Exit guarantee (replaces Lemma 9)

When the call returns (B', U, D):

* **X1.** U = Ũ(B', S), B' ≤ B, and every vertex of U is complete.
* **X2.** Every x ∈ D satisfies x ∈ Ũ \ U and B' ≤ val(x) < B.
* **X3 (witness).** Every v ∈ Ũ \ U has, on its shortest path, a vertex y in D with **val(y) = dis(y)**. Call y a *true-valued witness*.
* **X4.** Every vertex of S \ U is in D with value equal to its label.
* **X5.** D = ∅ if and only if B' = B. In a partial execution (B' < B), |U| > t³2^{lt} (the base case uses t³).

### 3.3 Loop invariant of Algorithm 3

These hold at the start of every iteration of the while loop:

* **A.** U = { v ∈ Ũ_P : dis(v) < B' }, and U is complete.
* **B.** Every x ∈ D lies in Ũ_P \ U, with B' ≤ val(x) < B. Each P_j satisfies P_j ∩ U = ∅, and if P_j ≠ ∅ its pivot p_j is in P_j and in D.
* **C (witness).** Every v ∈ Ũ_P \ U has on its shortest path a vertex y that is either
  * (i) in D with val(y) = dis(y), or
  * (ii) a complete member of some P_j with val(p_j) ≤ dis(y).

**Initially.** U = ∅ and B'₀ = min_j d[p_j], so B holds. For C, take v ∈ Ũ_P. Lemma 4 applied to the P_ini vertex on v's path gives a *complete* member y of some P_j on that path. Then val(p_j) = d[p_j] ≤ d[y] = dis(y), which is witness (ii). This also gives dis(v) ≥ dis(y) ≥ B'₀, so A holds.

**Entry conditions for the child call (replaces Lemma 8).** S_i consists of all x ∈ D with val(x) < B_i, plus the members y of pulled pivot groups with d[y] < B_i.
* E0 holds because value ≥ label.
* For E1: take v ∈ Ũ(B_i, S_i). Its path visits some vertex of S_i ⊆ Ũ_P \ U, so v ∈ Ũ_P \ U (by A, v cannot be in U). By C, v has a witness y with dis(y) ≤ dis(v) < B_i.
  * For witness (i), val(y) = dis(y) < B_i, so y was pulled.
  * For witness (ii), val(p_j) ≤ dis(y) < B_i, so p_j was pulled. Line 13 then adds y, since d[y] = dis(y) < B_i.

  Either way y ∈ S_i and y is complete.
* E2: Ũ(B_i, S_i) ⊆ Ũ_P \ U, and only U has been settled inside this call.
* E3: take v ∉ Ũ(B_i, S_i) with dis(v) < B_i.
  * If v ∉ Ũ, use E3 of the parent.
  * If v ∈ Ũ \ Ũ_P, then v ∈ W is complete (Lemma 4).
  * If v ∈ U, it is complete.
  * If v ∈ Ũ_P \ U, the E1 argument would put v inside Ũ(B_i, S_i), which is a contradiction.

  Note that Lemma 8's own premise, {x ∈ Y : d[x] < B_s} ⊆ Y_s, is stated with labels and is false in the presence of stale pairs. The witness argument above is what replaces it.

**Maintenance.** Assume the child satisfies X1–X5 by induction.

* **B' is monotone.** Every s ∈ S_i has dis(s) ≥ B'_{i−1} by A. If the child is partial, U_i ≠ ∅, so B'_i > dis(s) ≥ B'_{i−1} for some s. If the child is full, B'_i = B_i ≥ B'_{i−1}.
* **A.** "⊆": U_i ⊆ Ũ_P and dis(U_i) < B'_i. "⊇": take v ∈ Ũ_P \ U with dis(v) < B'_i. Its witness lies in S_i, so v ∈ Ũ(B'_i, S_i) = U_i.
  As a consequence, dis(U_i) ⊆ [B'_{i−1}, B'_i). This gives **Lemma 10's disjointness, now with a correct proof.**
* **B.**
  * Merged pairs from D_i have keys in Ũ(B_i, S_i) \ U_i and values in [B'_i, B_i).
  * Old pairs have values ≥ B_i. Any old pair whose vertex lies in U_i is **removed by F1. This is exactly the step the paper skipped.**
  * A vertex v inserted at Line 24 has value d[v] ∈ [B_i, B). By the E3 consequence, v ∈ Ũ. If v were in Ũ \ Ũ_P, then v ∈ W is complete, so the relaxation forces pred(v) = u ∈ Ũ_P, a contradiction. So v ∈ Ũ_P. Also v ∉ U ∪ U_i, since those vertices have dis < B'_i ≤ B_i ≤ val(v) = d[v].
  * Pivots: if p_j ∈ U_i, then j ∈ J and it is reselected. If p_j was pulled but not settled, it is back via X4. Line 26 inserts its new pivot.
* **C.** Let v ∈ Ũ_P \ (U ∪ U_i), with old witness y.
  * *y ∉ U_i, witness (i).* If y was pulled, then y ∈ S_i \ U_i, so y ∈ D_i with value d[y] = dis(y) (X4). Otherwise y is still in D, and F1 does not touch it.
  * *y ∉ U_i, witness (ii).* The new value of p_j is at most its old value: it was reinserted via D_i at its label, or reselected as the argmin label (≤ d[y] = dis(y)), or replaced at Line 26 by a vertex of smaller label.
  * *y ∈ U_i.* Let a be the **last** vertex of v's shortest path lying in U_i, and let b be its successor (b exists because v ∉ U_i). Then a is complete and dis(b) = dis(a) + w_ab.
    * If dis(b) < B_i: b's path visits S_i, so b ∈ Ũ(B_i, S_i) \ U_i. By X3, b has a true-valued witness in D_i on its path, which is also v's path, and that witness is not in U_i, so F1 keeps it.
    * If dis(b) ≥ B_i: Line 23 relaxes (a, b) with value dis(b) ∈ [B_i, B). The relaxation is valid, so b is inserted with value dis(b).

    In both cases v gets a true-valued witness.

**Loop exit and finalization.**

* If D = ∅, every witness is gone, so by C, Ũ_P = U. Then B' = B (F2) is consistent with A, and the call is a full execution.
* Otherwise the loop stopped because |U| > t³2^{lt} and D ≠ ∅, so the call is partial with the size required by X5. Lines 31–37 are unchanged:
  * W' is complete. If v ∈ W' were incomplete, then v ∈ Ũ_P with dis(v) < B', which contradicts A.
  * X1 follows from A plus Lemma 4: Ũ \ Ũ_P ⊆ W, and that part is complete.
  * For X3 with v ∈ Ũ_P \ U, a witness of type (ii) is a member y ∈ S of P_j with dis(y) ≥ B'. (If dis(y) < B', then y ∈ U, contradicting P_j ∩ U = ∅.) Line 33 inserts y with value dis(y).
  * For X3 with v ∈ Ũ \ Ũ_P: its whole path from its Q-root lies in W and is complete. Either the root has dis ≥ B' (inserted by Line 33), or the edge leaving W' (the set of vertices with dis < B') is relaxed by Line 36 with its true value.
  * X2 and X4 follow as in the paper's proof on p. 16. X5 follows from F2.

**Base case.** With F3, Algorithm 4 is plain Dijkstra stopped early, and it returns B' = min value in D (or B if D is empty). X1–X5 then follow from the standard Dijkstra frontier argument.

**Global consequence.** By E2, together with "U ⊆ target" at every level, **every vertex is settled exactly once in the whole run.**

---

## 4. The running time (Lemma 11) survives

| ingredient of Lemma 11 | what it needed | status after repair |
|---|---|---|
| Observation 7 / §3.4.1 item 6 (each edge inserted at Line 24/37 or Alg. 4 Line 8 at most once) | each u settled once; the disjoint intervals [B_{X_{i+1}}, B_{X_i}) | settled-once now proved (E2); intervals from A |
| Lemma 10: U_i disjoint, U = ⊔U_i ⊔ W' | dis(U_i) ⊆ [B'_{i−1}, B'_i) | proved in A above |
| T2 and T5,par and T6 (\|S\| ≤ \|U\|/t, \|S_i\| ≤ \|U_i\|/t for a partial child) | partial ⇒ \|U\| > t³2^{lt} | X5, via F2 |
| T2, full child: p_j ∈ U_i | S_i ⊆ U_i when B'_i = B_i | X1: U_i = Ũ(B_i, S_i) ⊇ S_i |
| T5,full: the g_j old pivots lie in g_j distinct U_i, and F_j has ≥ g_j − 1 cross edges | U_i disjoint; F_j ⊆ Ũ = U in a full call | holds |
| Σ\|Q_Y\| ≤ \|U\|(δ + l/t) | insertion edge used once | holds (Observation 7) |
| Merge precondition (all of D_i below all of D) | values in D_i < B_i ≤ remaining values | unchanged; F1 only deletes |
| **new:** F1 deletions | O(1) amortized DELETE | O(\|U_i\|) per child, i.e. O(\|U\|) per call, absorbed by T3 = C′δ\|U\| |
| **new:** F2 and F3 | | O(1) per call |

So Lemma 11's bound C|U|(l + log t) log t + Ct|N⁺(U)| + Ct|E(U)| + Ct·Σ|Q_Y| holds unchanged. Theorem 1 follows exactly as in the paper.

---

## 5. Evidence

Label names in the code: `X5` there is X4 here, and `XZ`/`Xsize` there are X5 here. `B` and `C` match the loop invariants.

`bmssp_sim.py` is a direct implementation of Algorithms 2–5, using a dictionary in place of the block structure. It has flags for F1/F2/F3. With `check=True` it asserts E0–E3, A–C (after every iteration), X1–X5, the Merge precondition, and S_i ⊆ U_i for full children. It also asserts the T5,full inequality per pivot group, and it counts insertions per edge and the Q-appearances per vertex.

`python3 run_experiments.py 400` (400 random graphs, n ≤ 500, small thresholds so that partial executions and depth ≥ 3 recursion are common):

| variant | instances passing all checks |
|---|---|
| printed | 32 / 400 |
| F3 only | 84 / 400 |
| F1 + F3 (no F2) | 357 / 400 (fails X5) |
| F1 + F2 (no F3) | 104 / 400 (fails X1 in the base case) |
| **F1 + F2 + F3** | **400 / 400**; paper thresholds t = 2: 100/100, t = 3: 100/100 |

`python3 stress.py 300` runs the same checks on five graph shapes: random, small and zero weights, grids, layered DAGs with back edges, and long paths with shortcuts. A third of the instances use the paper's thresholds (t ∈ {2, 3, 4}).
Result: **repaired 300/300 pass every check**. Printed: the bookkeeping fails on 208/300, with **0 wrong distances**.

*Ties.* The paper makes all path lengths distinct with 4-tuple labels (§2.3). The simulator compares plain numbers instead, so `stress.py` perturbs every weight to w·10⁹ + (random value below 10⁶). This keeps each family's shape while removing ties. On the raw tie-heavy weights the simulator's own invariant checks misfire, and the printed variant never terminates on zero-weight cycles. Both are artifacts of the missing tie-breaking: the same seeds pass once ties are broken.

## 6. What this does *not* establish

* The proof in §3 is a full argument at the level of detail of the paper's own §3.5. It has **not** been machine-checked.
* I checked the ICALP version only. The arXiv v2 (2602.07868) may differ in line numbers or wording.
* The simulator does not implement the 4-tuple tie-breaking. All tests use weights that make path lengths distinct, so the tie-breaking rule itself is untested.
* The experiments check logic and invariants on graphs up to a few thousand vertices. They cannot confirm asymptotics. The time claim rests on the table in §4.
* I did not determine how badly the *unrepaired* algorithm can blow up in the worst case. On random graphs it repeats work only by a constant factor, but the repetition count grows with depth, and no bound is proved.
