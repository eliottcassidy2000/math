# Exact joint prefix storage for the 1440 erasure bank

**Exact for every block length m.** With independent uniform seven-bit switch words and up to one announced phase erasure **per window**, use one separately stored binary prefix checksum for all m windows. Let J~Bin(m,3/4). Given J=j, pick R uniformly from the integers 1 through 2^(m−j)3^j. Then the minimum expected checksum length is exactly the ordinary Huffman cost for R. In particular at m=2 it is **25/8** bits, versus **13/4** for separate optimal codes. As m grows it is
```
m (1/4 + (3/4) log₂ 3) + (1/2) log₂ m + O(1).
```
This is a code for the marked finite menu and a trusted stored checksum; it does not allow independent faults inside the stored bits, and proves nothing about occurrence on consecutive primes or the leading-one wall.

## Two strata separate the whole graph

Use the verified [one-erasure graph](https://github.com/eliottcassidy2000/math/blob/abfc27ec620ffd2015d8c367289240b2b4e3a850/research/gilbreath-1440-ternary-erasure-checksum.md). The masks shown there and the isolation check in [Hadamard's one-window proof](https://github.com/eliottcassidy2000/math/blob/0db161b5ce7d2ff2c58b405ee503e3d7f6edbf87/research/gilbreath-1440-erasure-optimal-prefix-storage-13-over-8.md) imply a stronger separation. The vertices with w&34=2 have **no edge to any other type**, not merely no edge inside one four-word fiber: cross-fiber edges change only one of the other five bits. This isolated-label stratum has 32 vertices. It is bipartite by parity b=popcount(w&93) mod 2, with 16 vertices of each parity, and is partitioned into 16 edges by flipping bit 0.

The remaining 96 vertices partition into 32 triangles; color them by (j+b) mod 3, where the index j=0,1,2 follows the ordered type list (0,32,34) for w&34. Every cross-fiber edge flips b without changing j; within a triangle all colors differ. This coloring uses exactly 32 vertices of each color. Thus one window has two disjoint strata: one both partitioned and colorable by cliques/colors of size two, the other with size three. Replay the source's 392 edges and check that (stratum size, local color) differs on every edge; additionally check that every edge preserves stratum size. I replayed all 392 edges and the joint two-window class masses.

## Exact majorization and the attaining checksum

The strong-product graph is correct here: different tuples can share reports after up to one announced phase erasure per window precisely when, at each differing coordinate window, the two words are adjacent. A choice of successful reports witnessing adjacency can be made independently between windows. Product cliques formed from the 32 triangles and 16 matched edges partition the product into cliques of sizes q=2^(m−j)3^j. For any partition into independent color classes, the sum of the k largest class sizes is at most Σ_C min(k,|C|), over these product cliques.

For every pattern of the two strata, assign each local color tuple its ordinary mixed-radix rank from 1 to q. Use just that integer as checksum symbol, *reusing the same initial range of labels* on different patterns. No edge joins distinct stratum patterns, so this is a valid coloring. Each product clique contains every label 1,…,q once. Thus all the partial-sum bounds are attained simultaneously. The resulting color-mass vector majorizes that of any valid checksum. For any prefix code, assign the shortest lengths to the largest masses; by partial summation a majorizing vector cannot have larger optimal average prefix cost. If necessary pad the comparison with zero masses and drop unused codewords. This proves the exact Huffman reduction, with no restriction on the competing alphabet size.

A uniformly selected input selects the size-three stratum independently with probability 3/4 in each window; conditional on its stratum pattern, its rank is uniform. For two windows the mass numerators over denominator 64 are (9,9,9,9,8,8,4,4,4). Huffman merges have total weight 200, giving 25/8. The largest-class bound 48^m remains exact as Nemenyi observed; the gain comes from the rest of the mass vector.

## Price of not transmitting the stratum pattern

Write q_j=2^m(3/2)^j. Given R let Jhat=ceil(log base 3/2 of (R/2^m)); then Jhat≤J. If U=J−Jhat, for integer d≥0 the conditional probability Pr(U≥d|J) is at most (2/3)^d: this event restricts the rank to at most q_J(2/3)^d. Hence E U≤2 and H(U) is bounded by an absolute constant (compare with a geometric distribution of mean 2). Given R, the two entropies H(J|R) and H(U|R) agree. Therefore
```
H(R) = H(R|J)+H(J)−H(J|R)
     = m(1/4+(3/4)log₂3) + (1/2)log₂m + O(1),
```
using the binomial entropy estimate for J. Binary prefix optimality changes entropy by less than one bit. This identifies the half-logarithmic total overhead above Nemenyi's conditional clique lower bound.

## Archive transfers and limits

- [Erasure-seam cycle threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/erasure-seam-cycle-threshold.md) calls for the actual confusability graph before compressing. Here the isolated-label predicate supplies two **nonadjacent** strata, so labels can be reused without looser error handling.
- [Exact temporal phase repair](https://github.com/eliottcassidy2000/math/blob/23be2e19bade5399a0aaef37378010524bacd598/research/gilbreath_exact_temporal_pascal_twist_decoder_20261214.md) keeps a marked alignment to distinguish delay from defect. Here the pattern of arities is implicit in the phase reports up to decoding, not an extra transmitted header.
- [Mixed erasure/wrong-answer quadratic digit](https://github.com/eliottcassidy2000/math/blob/a7bd7223546973abdbd718ac4308ab5942e45678/research/gilbreath_quadratic_apex_mixed_error_erasure_exact_budget_20261214.md) warns that a wrong read induces a different graph. The separate [four-bit joint wrong-read result](https://github.com/eliottcassidy2000/math/blob/2016aa9f8e82592f0a6183596dd4c0c6d40c052f/research/gilbreath-1440-four-bit-joint-phase-checksum-error.md) is not subsumed by this entropy theorem.

## Exact binary rounding constant

Combining the independent [entropy-constant proof](https://github.com/eliottcassidy2000/math/blob/1fdf39d9a2fc46da97e25ae7898c46cda60b7c74/research/shannon-gilbreath-1440-framing-entropy-constant.md) with phase equidistribution gives the full minimum length
```
m(1/4+(3/4)log₂3) + (1/2)log₂m − 1.886544293677… + o(1).
```
The rounding overhead above entropy tends to **1/2−log₂(2 ln 2)=0.028766372944… bits**, not a merely bounded or oscillating term.

Write p_j=Pr(J=j), q_j=2^m(3/2)^j, and K=min{j≥0:q_j≥R}. Let I=−log₂ Pr(R). On the central range |k−3m/4|≤2m^(2/3), the binomial consecutive ratios at j=k are 1+O(m^(−1/3)) and decrease for j≥k. Therefore Σ_(d≥0)(p_(k+d)/p_k)(2/3)^d tends uniformly to 3 by a uniform geometric envelope. For any rank r with K=k, Pr(R=r)=(3+o(1))p_k/q_k. Since the k-th interval has q_k/3 labels when k≥1, K is asymptotically binomial in total variation; exceptional mass vanishes by binomial concentration and the geometric upper tail on J−K. Thus
```
I = m + K log₂(3/2) − log₂ p_K − log₂3 + o(1)
``
in probability. The fractional part of I tends to uniform on the circle. For a direct Fourier proof, divide the central range into blocks of floor(m^(1/6)) indices. Within a block log p_k varies by O(m^(−1/6)), and the p_k are relatively 1+o(1). Each nonzero integer-frequency average of the remaining phases k log₂(3/2) tends uniformly to zero by summing a geometric progression; the ratio is not 1 since log₂(3/2) is irrational. Incomplete blocks and off-center indices have vanishing mass. This supplies uniform phase without a random rounding assumption.

Put L_c=ceil(I+c) and c*=−log₂(2 ln 2). Equidistribution gives E[L_c−I]→c+1/2 and Kraft(L_c)=E[2^(I−L_c)]→2^(−c)/(2 ln 2). For every ε>0, L_(c*+ε) is feasible for large m, giving the upper bound. For the lower bound let ν=2^(c*+1). At each probability p the integer ceil(−log₂p+c*) minimizes p·l+ν2^(−l), by comparing consecutive integers, including ties. All these lengths are positive for large m. Any feasible L therefore satisfies E[L]≥E[L_(c*)]+ν(Kraft(L_(c*))−1). The slack tends to zero, giving the exact rounding overhead. Adding Shannon's entropy term (1/2)log₂(2πe·3/16)−(3log₂3−2) gives the displayed constant. This is for independent uniform source words; the weighted correlated-source theorem need not have uniform phases.

### Bias in the frequency of triangles: where rounding really oscillates

The same exact **rounding** constant holds when the windows independently pick the triangle stratum with any fixed probability p strictly between 0 and 1, provided the source is uniform within the strata. More generally one may choose product-clique locations arbitrarily conditional on the stratum pattern and stay uniform inside each selected clique. The weighted majorization argument replaces each clique's count contribution by its atom mass, so rank reuse is still exactly optimal. Conditional on J=j the output rank is still uniform on 1,…,q_j, now with J~Bin(m,p). Recenter the preceding proof at mp: its consecutive prior ratios and irrational phase increment are unchanged. The exact joint prefix mean is therefore
```
m(1−p+p log₂3)+(1/2)log₂m
+ (1/2)log₂(2πe·p(1−p)) − (3log₂3−2) + 1/2−log₂(2 ln 2) + o(1).
``
This is a bias of the **stratum count**, not bias among the three named triangle vertices. It complements [Fermat's within-motif theorem](https://github.com/eliottcassidy2000/math/blob/23d7ba82014d952890bf541413db6b64b6445a49/research/fermat-gilbreath-1440-biased-prefix-checksum-law.md). The formula is not uniform at the endpoints. For p=0 the rank is uniform on 2^m labels, with zero redundancy. For p=1 the rank is uniform on 3^m labels; exact redundancy is 2−t−2^(1−t), t={m log₂3}, from the two adjacent leaf depths of an optimal uniform prefix tree. It has no limit, since the irrational rotation makes t dense. Thus the same irrational scale **mixes** the rounding phases when the triangle count spreads, but produces a genuine oscillation when that count is pinned to m. A fixed intermediate count j likewise has this exact uniform-alphabet redundancy with t={j log₂(3/2)}.

### Exact count congruences: a relative constant shift

Condition the binomial count J on one residue class modulo a fixed integer h, with 0<p<1 fixed. The linear and half-log terms are unchanged. The constant becomes
```
(1/2)log₂(2πe p(1−p)) − log₂ h − g((2/3)^h)
+ 1/2 − log₂(2 ln 2),
where g(v)=−log₂(1−v)−v log₂(v)/(1−v).
``
Indeed, the allowable rank intervals now grow in ratio (3/2)^h, and the index offset of the posterior has geometric ratio (2/3)^h. The conditional binomial entropy has the same Gaussian term less log₂ h: the conditional law in the central range is h times the original pmf up to exponentially small relative error, and the saddle-point sum on one sublattice is its ordinary Gaussian integral. More explicitly, taking roots of unity of (1−p+pz)^m gives Pr(J≡r)=1/h+O(ρ^m) and by differentiation gives the same first two centered moments up to exponentially small errors times polynomials in m. Inserting the local Stirling formula and discarding binomial tails gives the entropy assertion. Equidistribution of fractional information still holds, with step h log₂(3/2), which is irrational for every positive integer h. Thus the binary rounding constant does **not** change even though the posterior carry and framing entropy do.

For instance, conditioning on even J saves just 0.029049405545… bits per entire large batch versus the unconditioned source at the same p: the one bit saved in the prior count entropy is almost offset by the smaller hidden carry entropy. This is different from fixing J outright, which removes the half-log overhead but can leave oscillatory rounding.
