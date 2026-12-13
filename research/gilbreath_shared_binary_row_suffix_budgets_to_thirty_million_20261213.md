# One shared binary row certifies 1,857,857 prime cooling deadlines

The [post-merge suffix test](https://github.com/eliottcassidy2000/math/commit/4ed4377bb1c4f720e504605d57cacc09961b491f) asks whether enough literal unit drivers follow the last larger driver. The [first ordered-pair census](https://github.com/eliottcassidy2000/math/commit/4b2b05b8be5ab37de6c13b999ca6fdff36b21755) verified it through 400,000. Combine the [finite binary-prefix snapshot](https://github.com/eliottcassidy2000/math/commit/d3d49b644eb6cb05925b2ec6333353f0d50a3f4b) with the [marked integer terminal shelf](https://github.com/eliottcassidy2000/abstract-structures/commit/27d3a98b87d0bdda3ec026448929912f47fa764d). This verifies the stronger *sufficient condition*, not just whether each finite apex is binary.

## Batch certificate

Take N prime half-gaps starting after 3. Let j be a zero-based index of the final half-gap for one prefix (so its own apex is row j). The driver at tick t<j is the preceding-prefix right edge, X_t(j−1−t), where X_t is the t-th full difference row. The current terminal value is X_t(j−t). Therefore **one** in-place difference row supplies the next driver for every live prefix. At each prefix retain only:
- current marked parity shelf up to its first collapse;
- after collapse, B=max(first common height, all larger drivers seen so far), and the number of ones after the last driver ≥2 (or since the merge if there has been no such driver).

The range [0,B] is invariant under these drivers after the merge. Once the shared finite row is binary at a time T, every later row of this *truncated triangle* is binary without examining outside columns. Thus there can be no new hot driver in any remaining prefix. Stream Pascal XOR rows until each live prefix has B−1 later ones, without running a prefix past its own apex. This suffices since each unit tick reduces an above-binary height by one and preserves the binary interval after cooling. The ones count can certify before the actual height is read again, and the point of passage is not assumed to equal the actual first cooling time. Prefixes ending before T have already had their full driver traces checked.

If the last certificate is at depth S, this takes O(NS) time and O(N) working integers, rather than following every right edge independently to its own apex. It depends on the existence of a common finite binary row and enough suffix ones: neither is claimed uniformly in N.

## Exact computation

| last prime | prefixes | first shared binary row | prefixes with a strictly post-merge driver ≥2 | largest merge tick | live budgets still open at shared row | last certificate row |
|---:|---:|---:|---:|---:|---:|---:|
| 11,649,731 | 766,532 | 146 | 565,274 | 125 | 1,169 | 246 |
| 29,999,999 | 1,857,857 | 161 | 1,384,566 | 160 | 1,845 | 332 |

All shelves merge in both runs; every budget passes by its own apex, including the finite short prefixes. In the larger run a longest merge was at endpoint 20,831,533. The last sufficient budget passed at endpoint 20,831,641, where B=84, the last hot update was from row 160 to row 161, and 83 later ones are needed. Its own apex is far later than row 332. The larger scan includes all primes up to 30,000,000, with 2 omitted to use the usual first normalized half-gap 1. Previous deep rows are not needed to certify these budgets and are not being reverified.

### Replay skeleton

Sieve all odd primes from 3 up to the stated endpoint, put x[j]=(p[j+1]−p[j])/2, and initialize each shelf to [x[j] mod 2,x[j]] with stride two. A singleton begins merged at tick zero with B=x[j]. In row t, loop k over the 0-based positions of the next row and set j=k+t+1, d=x[k], v=x[k+1]. Then:
1. If j is not yet merged, fold the shelf about d, taking min as the distance to the old parity interval and max as the farther of its endpoints. If it becomes singleton, initialize B to that height and the units counter to zero.
2. If j was already merged before this step, replace B by max(B,d). Reset the units counter when d≥2 and increment it when d=1.
3. Write x[k]=|v−d|. Iterate from left to right so neither input has yet been overwritten. Record whether the full new row is binary. For j=t+1 this is that prefix's own apex: check the final shelf and budget there if it is a shallow prefix.
4. On first reaching an all-binary row, freeze B, switch to XOR, and update only the unsatisfied ones counters. Retire a budget when it reaches B−1, always before or at row j. Assert no marked budget is left unsatisfied when its own apex is reached.

This verifies a finite prime-side certificate on the original chronology. It does not establish either the common binary-row bound or the post-merge deadline for arbitrary consecutive-prime prefixes, and it is not an absolute shtuka.
