# F1 experiment (5 random graphs per row, generated 2026-12-01)

Command: `python3 f1_experiment.py 5 10000,20000`

| n | m (avg) | t | δ | variant | correct distances | runs with a vertex finished twice | extra finishes per run | distinct vertices finished more than once, per run | vertices in two Uᵢ of one call, per run | most times one vertex was finished | work vs repaired |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 10,000 | 29,997 | 5 | 3 | printed | 5/5 | 5/5 | 11,641 | 5,835 | 5,886 | 13 | 1.88× |
| 10,000 | 29,997 | 5 | 3 | no F1 | 5/5 | 5/5 | 11,641 | 5,835 | 5,886 | 13 | 1.88× |
| 10,000 | 29,997 | 5 | 3 | repaired | 5/5 | 0/5 | 0 | 0 | 0 | 1 | 1.00× |
| 10,000 | 29,997 | 9 | literal 0.75 | printed | 5/5 | 5/5 | 8,248 | 4,822 | 4,822 | 10 | 1.55× |
| 10,000 | 29,997 | 9 | literal 0.75 | no F1 | 5/5 | 5/5 | 8,248 | 4,822 | 4,822 | 10 | 1.55× |
| 10,000 | 29,997 | 9 | literal 0.75 | repaired | 5/5 | 0/5 | 0 | 0 | 0 | 1 | 1.00× |
| 20,000 | 59,994 | 5 | 3 | printed | 5/5 | 5/5 | 28,359 | 12,472 | 12,486 | 14 | 2.07× |
| 20,000 | 59,994 | 5 | 3 | no F1 | 5/5 | 5/5 | 28,359 | 12,472 | 12,486 | 14 | 2.07× |
| 20,000 | 59,994 | 5 | 3 | repaired | 5/5 | 0/5 | 0 | 0 | 0 | 1 | 1.00× |
| 20,000 | 59,994 | 9 | literal 0.75 | printed | 5/5 | 5/5 | 14,540 | 9,133 | 9,133 | 11 | 1.48× |
| 20,000 | 59,994 | 9 | literal 0.75 | no F1 | 5/5 | 5/5 | 14,540 | 9,133 | 9,133 | 11 | 1.48× |
| 20,000 | 59,994 | 9 | literal 0.75 | repaired | 5/5 | 0/5 | 0 | 0 | 0 | 1 | 1.00× |
