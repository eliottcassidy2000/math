# Differentiating tournament class sizes

2026-12-02. A pointing calculus for tilings, with an exact all-size overlap formula. This builds on [THM-781, the presentation-fibre theorem](../../../01-canon/theorems/THM-781-hamiltonian-path-inverse-metagraph-fibre.md), and the [Hamiltonian-size-biased forest law](../session31_mirror_mrb_20261022/HAMILTONIAN_FOREST_SIZE_BIAS.md). The latter conditions on a reference Hamiltonian path and measures a forest. Here the second observer is another Hamiltonian path. See also [Alon on Szele's first-moment argument](https://web.math.princeton.edu/~nalon/PDFS/hamilton1.pdf).

## What the derivative marks

For class sizes [2,3,3,5], use F(z)=z²+2z³+z⁵. F'(z)=2z+6z²+5z⁴ describes classmates observed by a uniformly chosen student. The mean class size is 13/4; the mean of the student's class size including themselves is 47/13. In general the difference is Var(K)/E(K) under a uniformly chosen class.

In the tournament tiling model fix the reference Hamiltonian path. For an unlabelled class T write H=H(T) for actual directed Hamiltonian paths, a=|Aut(T)|, and K=H/a for the number of tiling perspectives. The automorphism action on the directed paths is free: preserving an ordered spanning path fixes every vertex. Thus the tilings of T are exactly the path orbits. Set
\[
F_n(z)=\sum_{T} z^{K(T)},\qquad N_n=2^{(n-1)(n-2)/2}.
\]
We have F_n'(1)=N_n. The coefficient of z^j in F_n'(z), divided by N_n, is the probability that a uniform tiling has j **other** tilings of the very same unmerged class. More generally F_n^(r)(1) counts ordered r-tuples of distinct tiling perspectives on a common class. Two independently selected tilings coincide in class with probability (F_n''(1)+F_n'(1))/N_n², including the possibility they are the same tiling.

There is a crucial distinction: marking r distinct actual paths modulo simultaneous relabelling gives
\[
\frac{(H)_r}{a}=K(H-1)_{r-1},
\]
not (K)_r. The first mark kills all automorphisms, so from that point on the other paths are actual individually distinguishable paths, not their orbits under the original group. At r=2, pairs whose second path lies in the first one's automorphism orbit contribute exactly K(a−1), and those whose orbit differs contribute aK(K−1). These extra readings are invisible in F_n itself. At size 3, both classes have K=1, so F_3''(1)=0; nevertheless the directed triangle contributes two ordered distinct actual-path pairs up to simultaneous relabelling. This is the first clean warning against identifying presentations with paths without checking symmetry.

## What converse merging adds

Let S(z) enumerate self-converse classes and let P(z) enumerate unequal converse pairs once with their common K. The unmerged polynomial is S(z)+2P(z); the merged polynomial is M_n(z)=S(z)+P(z²). Both have first derivative N_n at 1. But the second derivative difference is exactly
\[
M_n''(1)-F_n''(1)=2\sum_{\{T,T^{op}\}\ \mathrm{unequal}} K(T)^2.
\]
It counts ordered pairs of tilings made roommates **solely** by converse merging. At size 5, the increment is 52. This statistic counts all marked pairs inside merged nodes, not only the blue or black edges that are physically present.

## Exact overlap formula from the planted path

A different second moment is the automorphism-weighted sum
\[
\frac{1}{N_n}\sum_T a(T)K(T)^2
=\mathbb E[H\mid 1\to 2\to\cdots\to n]
=\frac{\mathbb E[H^2]}{\mathbb E[H]}.
\]
The first equality samples the uniform tiling. For the second, expand one factor of H into the indicators of all n! possible planted paths and apply label symmetry. This is the random-tournament version of the class-size oversampling.

Here is an exact formula for its conditional expectation:
\[
2^{-(n-1)}\left[n!+\sum_{m=1}^{\lfloor(n-1)/2\rfloor}
  (n-2m)!\sum_{r=1}^{m}2^r
  {m-1\choose r-1}{n-2m\choose r}\right].
\]
Mark a candidate second ordered path. Each of its unplanted edges has probability 1/2. A planted edge changes that factor by multiplying by 2 if used forward, and by 0 if used backward. Write those two multipliers as 1 plus a sign and expand over selected subsets of common edges of the planted path. A run of j selected edges must be traversed consecutively in its natural or reversed orientation by the candidate. Summing the signs for its two orientations gives 1+(-1)^j. **Odd runs cancel; only even runs survive.** If 2m edges are in r surviving runs, splitting m into r positive half-lengths has binomial(m−1,r−1) possibilities; placing the runs with a gap between neighbors has binomial(n−2m,r) possibilities. Contract the selected runs to get (n−2m)! orders of blocks, with the 2^r surviving orientation multiplier. The empty selection contributes n!.

In particular the expected size of a uniform labelled tournament's path set is n!/2^(n−1), and the ratio of the planted-path average to that average is 1+2/n+O(n^(-3)). For the expansion divide the bracket by n!: m=1 contributes 2(n−2)/(n(n−1))=2/n−2/n²+O(n^(-3)); m=2 contributes 2/n²+O(n^(-3)). For m≥3, the factor (n−2m)! binomial(n−2m,r)/n! is at most 1/[r! (n)_m], since each factor of the binomial's numerator is dominated by one of the r tail factors in the falling factorial (n)_(2m), leaving at least m factors. Bound (n)_m≥(n/2)^m and sum the composition counts with 2^r to bound all m≥3 by a geometric tail O(n^(-3)). Thus the n^(-2) coefficient cancels, even though both the conditional second moment and the individual run contributions are positive.

| order | tilings | sum of K² | sum of a K² | new ordered pairs after converse merge |
|---:|---:|---:|---:|---:|
| 3 | 2 | 2 | 4 | 0 |
| 4 | 8 | 28 | 32 | 2 |
| 5 | 64 | 540 | 632 | 52 |
| 6 | 1024 | 27800 | 29696 | 20924 |

The derivative can measure how the class fibres are filled, or how much the quotient hides, but a low-order moment cannot itself decide whether an exact odd Hamiltonian-path target occurs. The next structural refinement would be to mark not just the second observer but *where* the two perspectives agree, then ask how those relative orders change along a blue or black line.

Replay: node replay.js computes the path orbits directly through size six, tests the planted-path formula, and independently counts the cross-converse pairs.
