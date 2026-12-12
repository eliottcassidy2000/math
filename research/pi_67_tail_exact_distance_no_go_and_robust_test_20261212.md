# The 6/7 tail: exact distances cannot rule it out, but a robust annulus can

The target is to exclude an eventual decimal tail of π using only 6 and 7. Excluding that tail would imply, by finite pigeonhole, that one specific other digit occurs infinitely often. This is weaker than normality; the target is not proved here. The geometric bridge is a fixed-distance coloring lemma and a precise obstruction to transferring the usual Hadwiger–Nelson exact-distance witness to rational expressions in π.

## No exact-distance odd cycle in a one-variable rational field

**Lemma.** For any transcendental real α and any fixed distance d>0, the distance-d graph on Q(α)² is bipartite.

If there were an odd cycle, express every vertex coordinate as a rational function of α with rational coefficients. The equality of the edge squared distances is then equality of rational functions: subtract two expressions, clear denominators, and use transcendence. Specialize at any rational t avoiding the finitely many poles and zeros of the common nonzero squared distance. The resulting rational plane points form an odd closed walk, with each edge still of the same positive length. Choose one common denominator and scale the finite set to the integer lattice. The squared edge length is now one positive integer M.

When 4 divides M, both coordinates of every edge displacement are even; along the walk divide all displacements by 2, keeping their sum zero, and divide M by 4. Repeat until 4 does not divide M. If M is odd then every displacement has odd coordinate sum. If M is 2 modulo 4 then both coordinates of every displacement are odd. In either case an odd number of such displacements cannot sum to zero. This contradicts the assumed walk. Thus there is no finite odd cycle and the entire graph is bipartite.

In particular this applies to the Cartesian product of late decimal tails {10^nπ}, where braces mean fractional part: each coordinate is 10^nπ−floor(10^nπ) and belongs to Q(π). It holds **regardless of the digits**. Even taking arbitrary rational functions of finitely many tails cannot create an exact-distance odd witness. The same applies to a common rescaling in Q(π). This obstruction is independent of the reported [Hadwiger–Nelson five-color obstruction](https://github.com/openai/math/blob/main/lean/docs/158.md), which concerns the entire real plane, not the rational-function subplane.

There is an even simpler obstruction for the raw tails and rational target distances. An edge displacement has coordinates A+Bπ and C+Dπ with integers A,B,C,D, and for distinct raw vertices at least one of B,D is nonzero. Its squared length is a quadratic in π with leading coefficient B²+D²>0, hence is transcendental. In particular all exact decimal-power distance graphs on the raw Cartesian tail set are edgeless. This does not apply after adding algebraic square-root coordinates, nor to the tolerant graphs below.

## A tolerant test that does distinguish a hypothetical tail

The approximate-distance version avoids the specialization obstruction. Let K consist of decimals using 6 and 7 only. Translating by −2/3 replaces their digits by 0 and 1. At the first differing place k in one coordinate, the coordinate difference has magnitude in [8/9,10/9]·10^(−k). In K² take the earliest index k across the two coordinates. If exactly one coordinate differs at k, the second coordinate's difference is at most (1/9)·10^(−k). If both differ, both have the first interval. The two resulting Euclidean distance bands are
```
one early coordinate: [(8/9), sqrt(101)/9] ·10^(−k)
two early coordinates: [(8 sqrt(2)/9), (10 sqrt(2)/9)] ·10^(−k).
```
This is the [digit-scale band decomposition](https://github.com/eliottcassidy2000/math/blob/5acf74243b24a5535bbe01677212f88539267e31/05-knowledge/results/nemenyi_pi_67_tail_planar_digit_band_coloring_20261212.md). The minimum ratio from the upper end of one band to the lower end of the next is 8 sqrt(2)/sqrt(101), strictly larger than 9/8. Across adjacent scales it is larger still, at 4 sqrt(2).

**Uniform annulus certificate.** For every r>0, put an edge between points of K² whose distance is in [16r/17,18r/17]. This interval has endpoint ratio 9/8, so it meets at most one band. In the first band, color by parity of the sum of the two reduced k-th digits (exactly one changes across an edge). In the second, color by the reduced k-th digit of the first coordinate (both change). These are proper two-colorings. The result holds for an entire family of intervals at a uniform *relative* tolerance, not just exact distance zero error.

Hence, if for arbitrarily large N the Cartesian product of π's tails with indices ≥N contains an odd cycle with all side lengths in one such annulus, the eventual 6/7 tail is impossible. A single triangle far out only certifies a violation somewhere past its starting cutoff; it is not evidence of an infinite family unless the cutoffs tend to infinity. No late-witness theorem is established here.

## Why exponent two still does not settle it

Even accepting [OpenAI's reported exponent-two result for π](https://github.com/openai/math/tree/main/preprints/The-irrationality-exponent-of-pi-is-2-September-24-2026) does not settle the digit question from that exponent alone. [Bugeaud's Thue–Morse–Mahler theorem](https://www.numdam.org/item/AIF_2011__61_5_2065_0/) gives irrationality exponent 2 for the base-ten Thue–Morse decimal. Adding 2/3 puts every digit in {6,7}, with no carries, and a rational translation preserves the exponent. The exponent therefore does not exclude the hypothesis. In contrast, using analytic information specific to π to force the approximate-distance certificate at indefinitely late cutoffs would suffice; that is the missing input.
