# Fault budgets for the 8-, 9-, 11-, and 14-read five-bit toll plateaus

[Euler's finite prime-prefix replay](https://github.com/eliottcassidy2000/math/blob/d9e8da3f2784af66443dc67339eb8279aeb71e08/research/gilbreath-five-bit-eleven-read-jump-at-6532073.md) supplies disjoint choice blocks in successive toll banks. Combining [Weil's all-one verification model](https://github.com/eliottcassidy2000/math/blob/f90ce1b946d75d4cef34d0bc7eae1f2c9484e7f2/research/weil-gilbreath-six-toll-bank-binary-read-fault-budgets.md) with [Hardy's full classification model](https://github.com/eliottcassidy2000/math/blob/7cfd1f52cfea8e45a2a792be1a08bad236a144df/research/hardy-gilbreath-six-toll-full-classification-fault-budget.md) gives two distinct sharp budgets at every plateau. At 6,532,073, one wrong reply costs **15 XOR reads** to protect the actual tape, versus **20** to classify every candidate flag assignment. With at most two flags per read the costs are **18** versus **24**. At the [later fourteen-read plateau](https://github.com/eliottcassidy2000/math/blob/6b6dc7b90cf2a4f28fef2a8e7e82c203d7b74e3c/research/littlewood-gilbreath-toll-repair-coalescence-and-six-million-minimum-banks.md) the fixed one-wrong costs are **19** versus **23**, or **23** versus **29** using at most two flags per query.

## The inherited finite predicates

All relevant tolls are in [32,63]; the extra flag is exactly their sixth bit. In the notation of Euler's source, P are the five original mandatory flags, A,B,C are disjoint blocks of sizes 2,3,2, and E is the next three-way choice. D is a set of three mandatory flags that intersects E in one flag and otherwise avoids P,A,B,C.

* Through 6,526,789 the predicate is all of P, with at least one from each of A,B,C. This has k=8 required representatives and n=12 essential flags.
* From 6,526,799 through the last prime before 6,532,073, add the fourth OR block E. Then k=9, n=15.
* At 6,532,073 require all of D instead of the E clause (which D already satisfies). Then k=11, n=15. The two unused E alternatives are inessential here and not counted.
* Through 6,538,487, add the three compulsory depth-31 cells at columns 224638, 224643 and 224644. The same A,B,C choice blocks persist. Then k=14, n=18.

Write F for any such predicate, with k compulsory coordinates plus OR representatives in total and n essential flags. All faults concern answers to XOR queries; the low five-bit array is trusted. This note reuses the published predicate certificates, and reproduced the shared first-failure sites at 6,086,809, 6,362,141 and 6,526,799 on the pinned checker. This is not a new unconditional prime-prefix theorem for other methods or a proof of the infinite wall.

## Exact reduction for disjoint clauses

For w wrong and e erased replies, put d=2w+e+1. For testing the actual all-one assignment against all invalid assignments, restrict differences from all ones to the subspace constant on each OR block and freely variable on compulsory flags. It has dimension k and every nonzero vector corresponds to a bad assignment. So any sufficient fixed linear query bank must induce a binary linear k-dimensional code of distance d. Conversely, measure a distance-d encoding of the compulsory flags and a fixed representative of each OR block. Any bad input differs from all ones in at least one such coordinate. This proves the exact reduction, for arbitrary d.

For full classification, every nonzero n-bit difference z crosses opposite classes somewhere. If z touches a compulsory coordinate, apply it to an accepting assignment. Otherwise pick an OR block where z is nonzero and let its initial flag vector be z on that block, with all other blocks independently satisfied. The translated assignment fails at that block. Thus full classification requires a distance-d code on all n bits, and unique decoding suffices. Noiseless adaptive XORs still need n in the worst case: the number of accepting inputs is the odd product of (2^s−1) over the block sizes s, so some accepting parity-tree leaf must be a singleton.

For distance three the minimum n_code with dimension k_code satisfies the Hamming inequality 2^(n_code−k_code)≥n_code+1. In all dimensions used here the first length satisfying it is attained by a check matrix with distinct nonzero column labels 1…n_code. The labels include a basis and the first three columns sum to zero. Distance four costs exactly one extra query by puncturing for the lower bound and adding overall parity for the upper bound. Distance two needs just one more than dimension.

| Minimum physical reads | Model | No fault | One erasure | One wrong | One wrong + one erasure |
|---:|:--|---:|---:|---:|---:|
| 8 | Verify actual | 8 | 9 | 12 | 13 |
| 8 | Classify all | 12 | 13 | 17 | 18 |
| 9 | Verify actual | 9 | 10 | 13 | 14 |
| 9 | Classify all | 15 | 16 | 20 | 21 |
| 11 | Verify actual | 11 | 12 | 15 | 16 |
| 11 | Classify all | 15 | 16 | 20 | 21 |
| 14 | Verify actual | 14 | 15 | 19 | 20 |
| 14 | Classify all | 18 | 19 | 23 | 24 |

For at-most-two-flag XOR queries, the relevant number of vertices q is one plus the dimension, treating a single-flag query as an edge to ground. In verification, restrict to the constant-block subspace, which contracts the corresponding vertices. The resulting minimum cut must be at least d. In classification, use all vertices. Conversely any such graph works using representatives or all flags as appropriate. The optimum is q−1 for d=1 and ceil(qd/2) for d≥2. For even d use repeated cycles. For d=3 add to the cycle the antipodal matching when q is even. When q=2m+1 is odd add (i,i+m), i=0,…,m: every vertex is incident to a chord of circular distance m, so every proper cyclic interval with smaller shore of size at most m has a chord crossing it. Every cut not made by an interval already crosses at least four cycle edges. For larger odd d add further copies of the cycle. This proves the exact graph formula, with no repeats for d=2,3. It gives one-wrong costs (verification, full classification) of (14,20), (15,24), (18,24), (23,29) at the respective plateaus.

Exact replay enumerated the parity-check kernels for lengths 12,13,15,20 and all cuts on chorded cycles at q=9,10,12,16. The remaining check matrices use the same distinct-label construction; their rank and weight-three witness were checked directly. The two readout specifications differ even when the set of candidate toll addresses is unchanged.
