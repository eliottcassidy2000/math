# Exact interval sums add four valid partners to the universal row-174 bank

At the [single-bit 5,000-gap seam](https://github.com/eliottcassidy2000/math/blob/02a8ccc21a3a2666207ff2d3ad39caad9a1b5713/research/gilbreath-row174-single-bit-seam-full-fault-bank-classification.md), the row is good exactly when B=5417988 has displacement zero; the bad displacement is −1. Here displacements are in units of four prime positions. Asking for full integer subtotals rather than a mod-3 match bit increases the scope of minimum-size, distinct fixed banks:

| Acceptance target | Mod-3 match partners | Exact-sum partners |
|---|---:|---:|
| Accept the actual tape; reject all bad rows | 4,751 | **4,752** |
| Accept every legal tape with the actual row; reject all bad rows | 4,432 | **4,436** |

For full reports the exact acceptance partition can be decided by distance from the set of honest good words. Let D=2t+e+1, with t arbitrary wrong reports and e announced erasures. A minimum fixed bank of D checks, when it exists, must put B in every interval by the pure two-gap bad witness. For a pair of classes to have distance D, their answer sets must be disjoint coordinate by coordinate; conversely any overlapping coordinate gives a pair of actual realizable tapes at distance ≤D−1, making fault-robust separation impossible. On the actual-only task, the good endpoint value is always zero displacement. On the all-good task at partner u, it can vary over U(u), independently of the critical block. An oriented exact subtotal difference (relative to the actual subtotal, and up to the common factor two) is in U(u) or U(u)+1 depending on B. Thus the two exact tests are −1∉U(u), and U(u)∩(U(u)+1)=∅ respectively. These are per-coordinate conditions; no assumption of independence between different partners is needed.

The full reachable-set census on the 5,000 partners is
```
U(u)       count
{0}        4432
{0,1}       316
{-1,0}      248
{-2,0}        3
{0,2}         1
```
This gives exactly binom(4752,D) and binom(4436,D) minimum fixed banks for exact sums in the two models, respectively, for D within range. It does not claim impossibility for larger, nonminimal banks. The extra actual-only partner is 5416448. The four extra all-good partners are 5416257, 5416258, 5416448, and 5418705. A smaller alphabet than full sums retains the same bank: give one yes/no bit for membership in the set of good exact sums at that coordinate (or in the singleton actual sum for the actual-only target). The benefit is the choice of predicate, not more than one transmitted bit.

Replay: in the linked seam program, after backward pruning of A and before reading the diagram, tabulate `A[i].join()` for i≠B−5415500. Apply the named exact tests directly to each A[i], without reducing it mod 3. Compared with the original fixed mod-3 match format this keeps the signed values ±2 separate from the adjacent residue. The calculation is local to the certified window, not the full next doubling.
