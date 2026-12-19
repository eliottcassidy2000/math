# Exact butterfly rounding on a bounded-gap sequence of orders

**Result.** Let y be the optimized butterfly constant for Erdős #1033. There is a relatively dense (bounded-gap) set of integer orders n with a graph having more than n²/4 edges and maximum triangle degree sum at most ceil(yn). Every edge of this graph belongs to a triangle; its maximum book size is the nearest integer to the optimized center share times n. Combining this upper construction with [Stephen White's formalized lower bound](https://github.com/stephenwhite-research/math) gives h(n)=ceil(yn) on that set. This is a short independent rounding construction in a restricted regime, not a proof of the all-orders or density-one claim. [The public verification report](https://www.erdosproblemaday.com/day/1033-triangle-degree-sum-butterfly-constant-lean-rebuilt) records a kernel build for White's lower bound and notes that his paper presents stronger rounding claims separately.

## Dense bipartite rounding with one forbidden rectangle

Let shores have sizes a,b tending to infinity, with equal-sum nonnegative integer degree lists differing by at most a fixed constant C from fb and fa, respectively, where 0<f<1 is fixed. One can additionally forbid all edges between marked subsets of sizes at most delta·a and delta·b for any sufficiently small fixed delta.

Indeed, an integral max flow exists iff for every subset S of the first shore and U of the second,
```
d(S) - d(second shore outside U) <= number of allowed pairs in S×U.
```
Put x=|S|/a, z=|U|/b, and m=min(x+1-z,1-x+z). The margin for the complete rectangle and ideal degrees, normalized by ab, is (1-f)xz+f(1-x)(1-z), at least min(f,1-f)m/2. To see the last inequality, take x<=z and substitute x+1-z=m<=1; then xz+(1-x)(1-z)=m-2x(1-z)>=m/2. The other case is symmetric. Equal degree sums bound the normalized perturbation by C·m/min(a,b), using whichever of the cut or its complemented degree expression is shorter. The normalized number of deleted pairs is at most delta·min(x,z)<=delta·m. Thus every cut passes when delta+C/min(a,b)<min(f,1-f)/2. This works with different fixed fractions on the two shores as well, by taking their maximum. Integrality gives an ordinary simple bipartite graph.

## The two wings

Use the exact parameters from [Cames van Batenburg's butterfly optimization](https://woutercvb.github.io/Erdos1033_smalloptimization.pdf#page=2). Denote the five positive shares by x_A,...,x_E. AB, BC, AD, AE are complete; AC and DE have densities f,g strictly between 0 and 1; all other pairs and all parts themselves are empty. The prescribed edge density is exactly 1/4, and both triangle types ABC and ADE have degree sum y·n at the real optimum.

Consider orders with each of the following nine real numbers within epsilon of an integer:
```
n x_A, ..., n x_E; n f x_C, n f x_A, n g x_E, n g x_D.
```
Replace the shares by integer sizes and the four partial-block vertex degrees by integer baseline degrees, using nearest integers. If epsilon<1/10 the sizes sum to n. The two baseline triangle scores, including complete blocks, are integers within O(epsilon) of y·n (the constants are absolute for this fixed model). For sufficiently small epsilon they therefore equal the same integer K.

In DE, choose its edge total to be the smaller of the two shore baseline degree sums. On the other side lower by one at as many vertices as needed to balance. The mismatch is O(epsilon n), since both baseline sums are within O(epsilon n) of g x_D x_E n². The dense bipartite lemma without a forbidden rectangle realizes the lists. In AC choose the edge total as the maximum of the two shore baseline degree sums and the number of edges needed to bring the whole graph to floor(n²/4)+1. Both shore sums and that needed count are within O(epsilon n+1) of f x_A x_C n². On each shore raise the baseline by one at the requisite O(epsilon n+1) vertices. Use the lemma to forbid edges between raised vertices. Such a rectangle occupies only O(epsilon+1/n) of either shore; take epsilon small and n large. Even though both shores of AC may round up, no ABC triangle sees both increases. An ADE triangle sees at most one increase (at A, from AC); DE never increases either endpoint. Consequently all triangle scores are at most K+1.

Each partial-block degree is positive for large n, so all edges are supported. Each DE edge sees exactly |A| common neighbors; AC edges see |B|, and on complete pairs the book is a partial degree. At the displayed optimized parameters all these other numbers are strictly below |A| with linear slack (the nearest competing AC-side partial degree has leading term f x_A< x_A). Thus the maximum book is exactly |A|, not just (x_A+o(1))n. This connects the finite #1033 witnesses to the triangle-support condition in #600, but the book grows linearly; no fixed-cap gap in #600 follows. Compare [the prior butterfly/book dictionary](lagrange_erdos1033_600_butterfly_book_tradeoff_20261212.md).

## Why the exact orders have bounded gaps

Add the condition 0<yn−K<epsilon. Then K+1=ceil(yn). The simultaneous conditions are a relatively open set on the compact orbit closure of the nine-coordinate rotation above, since y is the integer-linear degree-sum expression in those coordinates. The set is nonempty: the vector returns arbitrarily close to zero. Moreover y is irrational (the rational-root test excludes every possible denominator, a divisor of 384, in its isolating interval in the cited sources). If near-zero returns approach y from the wrong side, take differences N−M of returns with N>M and the signed y-error at N smaller in absolute value than that at M. The signed error of N−M then has the opposite sign while every coordinate still tends to zero. Thus there are returns satisfying the positive-side condition. Any nonempty relatively open subset of a compact cyclic rotation has bounded gaps of visits: all backward translates by nonnegative integers cover the orbit closure, and compactness gives a finite subcover. Discarding finitely many small orders does not change the conclusion.

The next finite problem is to remove the near-return condition: with arbitrary fractional degree parts the marked rectangle may be macroscopic, so checking the true flow cuts, rather than charging two round-ups independently, is the appropriate test.
