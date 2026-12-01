# bmssp-repair

A simulator, an experiment, and a repair for the BMSSP recursion in

> R. Duan, X. Mao, X. Shu, L. Yin. **A Faster Directed Single-Source Shortest Path Algorithm.** ICALP 2026, LIPIcs 81:1–81:23. [arXiv:2602.07868](https://arxiv.org/abs/2602.07868)

The paper gives a deterministic O(m√(log n) + √(mn log n log log n)) algorithm for directed SSSP with non-negative real weights. We implemented its pseudocode (Algorithms 2–5) and found that, as printed, **it finishes vertices more than once**. The distances it returns are still correct, but the running-time proof assumes every vertex is finished exactly once. Below are the bug, its size on our test graphs, the root cause, and a three-line fix.

This is our own unrefereed work, done for a course presentation. We have not contacted the authors ourselves.

**Prior report.** The same problem in the STOC 2025 predecessor ([arXiv:2504.17033](https://arxiv.org/abs/2504.17033)) was found by Castro, Clementino and de Freitas while implementing it ([arXiv:2511.03007](https://arxiv.org/abs/2511.03007), v2, Dec 2025, section "Disjointness of Ui sets"). They make the same fix as our F1 (delete a vertex from D once it is complete). Their paper says the original authors confirmed both the problem and the fix, and the journal version of the 2025 paper ([JACM 73(6), article 36](https://doi.org/10.1145/3849867), Nov 2026) now deletes every vertex of Uᵢ from D after the recursive call (its Remark 3.6) and returns B′ = B when D is empty, matching our F1 and F2; the arXiv and STOC versions are unchanged. The ICALP 2026 pseudocode still leaves the deletion out, and its proof says explicitly that none is needed. What is new here: the measurements for the ICALP algorithm, F2 and F3, and a repaired proof.

## The bug: vertices are finished many times

A vertex is *finished* when it is added to the set U returned by some recursive call. In the paper's analysis this happens once per vertex: Observation 7 (each edge is inserted once), Lemma 10 (the Uᵢ of one call are disjoint) and Lemma 11 (the time bound) all rely on it.

We ran the printed pseudocode on random sparse directed graphs, using the paper's own thresholds:

- **Graphs:** n = 10,000 and n = 20,000 vertices, m ≈ 3n edges (3 random out-edges and 3 in-edges per vertex), random real weights, 5 graphs per size.
- **Thresholds:** t = ⌈√(log n · log log n / δ)⌉ as on p. 19 of the paper, with δ = 3 (t = 5) and with the paper's literal δ = ¼·min{m/n, log log n} = 0.75 (t = 9). Everything else (k, M, the size limits t³·2^{ℓt}) is exactly as in the paper.

| n | m (avg) | t | | correct distances | runs where a vertex was finished twice | extra finishes per run | vertices finished more than once, per run | most times one vertex was finished | work vs. repaired |
|---|---|---|---|---|---|---|---|---|---|
| 10,000 | 29,997 | 5 | printed | 5/5 | **5/5** | **11,641** | 5,835 (58%) | 13 | 1.88× |
| 10,000 | 29,997 | 5 | repaired | 5/5 | 0/5 | 0 | 0 | 1 | 1.00× |
| 10,000 | 29,997 | 9 | printed | 5/5 | **5/5** | **8,248** | 4,822 (48%) | 10 | 1.55× |
| 10,000 | 29,997 | 9 | repaired | 5/5 | 0/5 | 0 | 0 | 1 | 1.00× |
| 20,000 | 59,994 | 5 | printed | 5/5 | **5/5** | **28,359** | 12,472 (62%) | 14 | 2.07× |
| 20,000 | 59,994 | 5 | repaired | 5/5 | 0/5 | 0 | 0 | 1 | 1.00× |
| 20,000 | 59,994 | 9 | printed | 5/5 | **5/5** | **14,540** | 9,133 (46%) | 11 | 1.48× |
| 20,000 | 59,994 | 9 | repaired | 5/5 | 0/5 | 0 | 0 | 1 | 1.00× |

"Extra finishes" counts every finish beyond the first. "Work" is the simulator's count of elementary operations. The full table, which also shows that the same vertices land in two different Uᵢ of one call (contradicting Lemma 10), is in [`results/f1_experiment.md`](results/f1_experiment.md).

## Root cause: stale pairs in the parent's queue

Each BMSSP call keeps its own partial-sorting structure 𝓓 of ⟨vertex, value⟩ pairs (Lemma 6 calls the vertex the *key*). The stored value is a *snapshot* of the vertex's distance label d[v] at insertion time; `Pull` orders pairs by that stored value and never looks at the current d[v].

1. The parent inserts a vertex c into its 𝓓 with value 3, while c is still unfinished.
2. `Pull` returns a batch whose bound is 3; c (value 3) stays in 𝓓.
3. The child call on that batch finds a shorter path to c, lowers d[c] to 2, and **finishes c**. The child writes the new value only into its own 𝓓, and a finished vertex is not part of the 𝓓ᵢ it returns, so `Merge` (Line 15) never updates the parent's copy.
4. The parent's 𝓓 still holds c with the old value 3. A later `Pull` hands c out again, and the next child finishes c, and its whole shortest-path subtree below the bound, a second time.

The proof of Lemma 9 (p. 15) says "Uᵢ is not in 𝓓, no need to remove: ∀u ∈ Uᵢ, d[u] = dis(u) < B′ ≤ d_B[𝓓]". That compares the **current label** d[u] with a bound that holds only for **stored values**, so it doesn't apply to a pair whose stored value is stale. The threshold on Line 23 (insert only if d[u] + w ≥ Bᵢ) does not help either: it blocks *new* insertions of finished vertices, but the stale pair was inserted legitimately before c was finished. [`counterexamples.py`](counterexamples.py) reproduces this on a 4-vertex graph with shrunken thresholds.

## The fix

Three lines, two of them needed only once F1 is in place or in the base case:

```
Algorithm 3
15   𝓓.Merge(𝓓ᵢ)
15a  forall u ∈ Uᵢ do 𝓓.Delete(u)          // F1: drop pairs of vertices the child finished
...
30   B′ ← B′ᵢ; U ← U ∪ Uᵢ; i ← i+1; J ← ∅
30a  if 𝓓 is empty then B′ ← B              // F2: an emptied queue is a full execution

Algorithm 4 (base case)
8a   B′ ← smallest value in 𝓓, or B if 𝓓 is empty   // F3: the last Pull's bound can be too high
9    return B′, U, 𝓓
```

- **F1** is the fix for the bug above; Castro et al. use the same deletion in their implementation of the 2025 algorithm. `Delete` is O(1) amortized using the key → list-node table the data structure already keeps (p. 21), so the extra cost is O(|Uᵢ|) per child call, absorbed by existing terms. The bound of Theorem 1 is unchanged.
- **F2** is needed once F1 can empty 𝓓 while B′ < B; otherwise the call reports a "partial" execution with a small U, contradicting Lemma 3.
- **F3** fixes a separate base-case defect: relaxing the last pulled vertex can insert a value below the returned B′.

[`REPAIR.md`](REPAIR.md) has the full write-up: the repaired proof (a witness invariant that replaces Lemma 8 and gives disjoint Uᵢ), the cost analysis, and smaller issues we found in the paper.

## Reproduce

Python 3, no dependencies.

```bash
python3 f1_experiment.py 5 10000,20000   # the table above (a few minutes)
python3 counterexamples.py                # 4-vertex counterexample and the base-case example
python3 run_experiments.py 400            # invariant checks on 400 small random graphs
python3 stress.py 300                     # five graph families, a third with the paper's thresholds
python3 scale.py                          # repeated work as recursion depth grows
python3 sim_stoc2025.py 5 10000,20000     # the same bug in the STOC 2025 predecessor (about 10 s)
```

| File | What it is |
|---|---|
| `bmssp_sim.py` | Algorithms 2–5 as printed, with switches `fix_delete` (F1), `fix_empty` (F2), `fix_base` (F3), and optional checks of every invariant of the repaired proof |
| `f1_experiment.py` | The experiment above; writes `results/f1_experiment.md` |
| `counterexamples.py`, `shrink.py` | Hand-checkable counterexamples and the delta-debugging script that found them |
| `sim_stoc2025.py` | Algorithms 1–3 of the STOC 2025 paper as printed, with and without the deletion; checks Remark 3.8 (disjoint Uᵢ) |
| `run_experiments.py`, `stress.py`, `scale.py` | Invariant checks on random graphs and the growth of repeated work with depth |
| `REPAIR.md` | Full description of the problem, the fix and the repaired proof |

## Caveats

- The simulator follows the pseudocode but replaces the block-based data structure of Lemma 6 with a dictionary that has the same `Insert`/`Pull`/`Merge` behaviour; it measures operations, not wall-clock time.
- The paper breaks ties with 4-tuple path labels; the simulator compares plain numbers, and the random weights make ties practically impossible.
- The degree reduction of Section 2.1 is not implemented. The test graphs are generated with bounded degree instead (3 outgoing and 3 incoming edges per vertex), so the recursion runs on them directly.
- FindPivots' local Dijkstra uses a binary heap (Python's `heapq`) instead of a Fibonacci heap. This changes only the speed, not which vertices are found or finished.
- The repaired proof in `REPAIR.md` has not been machine-checked or refereed. We checked only the ICALP version of the paper.
- The experiments show repeated work on graphs up to 20,000 vertices. We have not determined how much slower the unrepaired algorithm can get in the worst case.

## License

MIT, see [LICENSE](LICENSE). The paper itself is © its authors, published under CC-BY 4.0 by LIPIcs.
