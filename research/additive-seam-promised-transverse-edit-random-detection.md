# Optimal randomized detection of a promised transverse edit

Assume the optimum partition is known and **one nonzero transverse edit is promised to exist**. There are q binary addresses and d quotient bits (for third-cost seam masks, d=3). One exact edge query returns whether its bad flag changed. Then the minimax expected number of queries to see the **first changed edge** is exactly
```
             3q/4 − dq/[2(2^d−1)] + 1/2.
```
At d=3 this is 15q/28+1/2. Full reconstruction can be completed using at most d further reads, or d−1+d/(2^d−1) further reads on average when there are at least two rows per color. This differs from the [worst-case adaptive budget when an unchanged board is also allowed](https://github.com/eliottcassidy2000/math/blob/0c45aad2da7a6ab2bead1135c7e828269c917573/research/ramanujan_additive_seam_exact_adaptive_direct_edge_reconstruction_20261213.md).

## Lower bound from the all-negative transcript

Put the uniform prior on edited vertices x and nonzero quotient forms beta, independently. For a deterministic reader, its queries up to the first changed flag follow one predetermined all-negative path. After t probes on that path, let r_x be the rank of the queried direction labels incident to x. The number of forms at x that survive is 2^(d−r_x)−1. Thus the probability the reader still has seen no change is exactly
```
        sum_x [2^(d−r_x)−1] / [q(2^d−1)].
```
The sum of the r_x is at most 2t. For an integral rank list between 0 and d with that budget, the displayed convex decreasing summand is minimized by using the whole available budget and balancing ranks as evenly as possible (move one unit from a rank at least two larger to the smaller rank). So the stated survival probability has a pointwise lower envelope, at every t. Averaging over a randomized reader's coins proves the same lower bound under the uniform prior, hence also a worst-case expectation lower bound.

## Simultaneous equality and reconstruction

Choose a uniformly random ordered basis of quotient directions, and a fixed linear lift of that basis to the address space. For each lifted direction in turn, query its full perfect matching of address pairs in an independently uniform random order, stopping at the first changed edge. After j completed passes every vertex has rank j; in the next pass each queried edge increments two previously unqueried ranks by one. Thus every prefix attains the lower envelope. For a fixed hidden beta, its coordinate word in the random basis is uniform among the 2^d−1 nonzero binary words; its first 1 is at phase J with E J=2−d/(2^d−1). For any fixed x the order of its matched edge in that phase is uniform from 1 through q/2. This yields the asserted exact expected detection cost equally for every mask.

A hit leaves only two possible edited vertices, the endpoints of the changed edge. From one endpoint, ask an edge to a *different* row with the same color as the other endpoint. The answer distinguishes the candidates, because the hit direction is already known to pair to one with beta. Then the earlier j−1 basis coordinates are zero, the hit coordinate is one, and at most d−j more edge reads determine all remaining values. This proves the stated reconstruction upper bounds. It does not claim the same detection-optimal schedule also minimizes full expected reconstruction cost.

Numerical lower bounds from the unchanged transcript are not interchangeable between the two promises: when the board may be unchanged, detecting no flipped edge is itself an output that requires a separate certificate.
