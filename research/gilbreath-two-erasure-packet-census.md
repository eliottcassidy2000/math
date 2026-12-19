# Two-erasure Gilbreath XOR packets: exact on 8,174 of 8,192 cuts

For the [published fixed per-cut discrepancy sets](https://github.com/eliottcassidy2000/math/blob/1b19d38f0f96840ca41fbb6f6d4fbe2b562b5729/research/gauss-gilbreath-linear-packets-on-sparse-off-wall-frontiers.md), the optimal number of linear reports with two flagged erasures at each cut is now bounded by **31,313–31,337**. In fact the exact per-cut optimum is certified on 8,174 of the 8,192 cuts, including four empty ones. The same separation works against one unflagged error per cut. There is no claim about nonlinear reports, cross-cut transmissions, alternate discrepancy sets, or the infinite prime conjecture.

## Five circuit words plus a subspace lower bound

Each nonzero rejected-mask output needs Hamming weight at least three. On 5,047 cuts one clean report suffices and its three copies are exact. For 2,696 cuts with two clean reports the exact robust count is five. On 2,695 of them the mask set contains x,y,x+y: the three images can have total weight at most twice the length, proving length at least five. The original two clean reports a,b give the robust five `(a,a,b,b,a XOR b)`.

The other 23 two-report cuts have no such triangle. By [Euler's five-word criterion](https://github.com/eliottcassidy2000/math/blob/53b417bedd13063883dbbd654dda1eaa587c9d3e/research/euler-gilbreath-two-erasure-five-word-test.md), solve the linear assignment to {0111,1011,1101,1110,1111}. Those five target vectors have just their full five-term relation. Choose a basis from the named masks and assign its members one of five colors, modulo color permutations. For any dependent mask, XOR the one-hot colors along its basis expression; the result must have weight one or four, which is exactly the image condition in F₂⁵ modulo the all-ones word. The search tests each constraint as soon as its highest basis index is assigned. Exactly 22 of the 23 cuts admit length four. The sole triangle-free failure is **cut 6097**; hence triangle-freeness is not enough. The replay constructs the linear functionals from each successful assignment and checks each rejected mask against them.

For the remaining 423 larger cuts, a d-dimensional binary subspace contained in M∪{0} gives a lower bound: its image must be a linear [n,d,3] code, so 2^d(n+1)≤2^n from the disjoint radius-one balls. The replay finds such subspaces and proves the lower bound on their actual vectors; it need not assume it found the maximum subspace. For an upper bound a Hamming parity-check extension of the existing noiseless packet with k outputs attains length k+r, where r is the least integer with k+r+1≤2^r. Take k distinct nonzero r-bit columns not equal to coordinate vectors, then append the r corresponding parity reports so the total lies in the kernel of that parity-check matrix. The subspace dimensions close the bound on 405 of the 423 cuts. The remaining 18 cuts account for exactly 24 reports of uncertainty.

| Cuts | Certified lower per cut | Constructed upper per cut |
|---:|---:|---:|
| 4 | 0 | 0 |
| 5,047 | 3 | 3 |
| 22 | 4 | 4 |
| 2,696 | 5 | 5 |
| 362 | 6 | 6 |
| 32 | 7 | 7 |
| 10 | 9 | 9 |
| 1 | 11 | 11 |
| 5 | 5 | 6 |
| 10 | 6 | 7 |
| 1 | 7 | 9 |
| 1 | 6 | 9 |
| 1 | 9 | 13 |

The explicit bank touches 27,443 physical bit positions, summed across cuts. If preserving exactly the original physical positions matters, replace each of the 22 four-report codes by a five-report extension of its original two clean reports: this gives 31,359 transmitted bits with the original 27,378 physical positions. Neither construction reads a wall bit or a depth-64 bit.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/6a07445fbf12b68235b2bd046661eff9bb1e6f3e/04-computation/gilbreath-packets-two-erasures.js) generates the masks, checks all constructed outputs have weight at least three, and checks the subspace census. Archive lenses: [named adaptive erasure banks](https://github.com/eliottcassidy2000/math/blob/45006b6184a5f6354feadb98c27a573563b65b0c/research/gilbreath-six-chunk-adaptive-erasure-banks.md) distinguish flagged and unflagged failures; [delayed parity projection](https://github.com/eliottcassidy2000/abstract-structures/blob/f3b0ac6/abstract-concepts/three-phase-parity-seam-delayed-projection.md) separates a quotient report from physical coordinates; [two-selector collar mass](https://github.com/eliottcassidy2000/math/blob/39649bcfa9288ab9876c6e80122f4b1448aae7b2/research/gilbreath-two-selector-8192-physical-collar-mass.md) keeps the exact charged input positions. Here the Fano and larger subspace witnesses price the information loss, not the prime-gap dynamics.
