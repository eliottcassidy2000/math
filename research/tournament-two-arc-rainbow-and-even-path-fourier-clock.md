# Two-arc rainbow faces, the alternating clock, and the Chan–Pak path polynomial

## The 24 faces and a hidden alternating observable

A face of the labeled four-vertex tournament cube is rainbow if varying its two selected arcs gives all four isomorphism types. Exactly **24** of the 240 faces are rainbow. The two free arcs must be opposite (disjoint), and the fixed 2-by-2 block between their shores must have exactly one arrow crossing against the other three. There are three opposite-arc choices and eight such fixed blocks each.

For necessity when the free arcs share vertex a, the remaining triangle must be transitive (otherwise the transitive type is impossible); say b→c→d with b→d. The source-plus-cycle class then needs b as source and d→a→c; the sink-plus-cycle class needs d as sink and c→a→b. Those realizations reverse all three arcs at a, not just the two free ones. For opposite arcs, a uniform intershore block forces transitivity. A block with two exceptions either is a checkerboard (a fixed directed four-cycle excludes transitivity), or has both exceptions in one row/column. In that case the opposite shore consists of two vertices with identical comparisons against both vertices of the first shore, and reversing its internal arrow is an isomorphism. The three-versus-one case is equivalent by relabeling or reversal to one fixed representative, whose free choices give the four score sequences 0123, 1113, 0222 and 1122. The transitive and strongly connected classes are opposite corners; the source and sink classes are the other opposite pair.

For H the number of directed Hamilton paths, these classes have H=1,3,3,5. Thus H itself is affine on every rainbow square: it has no two-bit mixed contrast there. Nonetheless define the closed-square observable
```
Q(T) = sum over the three undirected spanning 4-cycles of product of arc signs around the cycle.
```
Reversing a cycle direction changes four signs, so Q is unambiguous. Its class values are (1,−3,−3,1), i.e. Q=(H−3)^2−3. To verify them, the four score classes can be checked on one representative each (or by evaluating the three products on a rainbow square). Thus Q is constant on each diagonal and detects the missing two-bit contrast. Each monomial of Q contains four arcs; one uniformly random arc reversal multiplies its conditional mean by 1−8/6=−1/3. Meanwhile H−3, of degree two, decays by +1/3. This is a literal tournament counterpart to the opposite-sign rates in the [named pairing excursion](https://github.com/eliottcassidy2000/math/blob/f03d960be8f102ba4824e4b5216936c41bc34be7/research/paley-nine-mixed-excursion-exact-partner-return.md), not an identification of the clocks.

## All-size exact Fourier support and a disjoint-toggle obstruction

For any labeled n-vertex tournament, expand each path indicator as 2^(−(n−1)) times the product of (1+s_e) along the ordered path, where s_e is the signed arc along the traversal. The Walsh support of H consists **exactly** of linear forests whose nontrivial components are even-length paths. If an edge set F has k edges and c such components, its coefficient in the orientation-independent product convention for those components is
```
2^c (n−k)! / 2^(n−1).
```
Every selected edge set must be a subgraph of a Hamilton ordering, hence a linear forest. Each component must be a contiguous consecutive block. Flipping a block gives an opposite sign when its length is odd, pairing the contributions off; for even length both terms agree. Contract the c nontrivial blocks, order the n−k resulting blocks or singletons, and independently choose their two possible orientations. This proves the formula including nonvanishing, without a statistical approximation. For one uniformly chosen arc flip, the degree k component has eigenvalue 1−2k/binom(n,2). In particular the n=4 computation distinguishes an observable that was absent from H, rather than claiming that H itself had an oscillating degree-four component.

Let M be a matching of k marked arcs. An even path of length 2r contains at most r matching edges. Hence any Fourier monomial surviving the mixed difference in M must contain at least 2k arcs. If n=2k, this is impossible: **the full top interaction of the k disjoint switches vanishes on every frozen background**. Equivalently the total H over the even toggle choices equals the total over the odd choices of a perfect matching. If n≥2k+1 the degree bound is sharp, by arranging the k marked edges at alternating positions of a 2k-edge path and adding one unused vertex at the end. The coefficient of this forest is nonzero; the mixed read is therefore nonzero on at least one frozen background. This formalizes a toothpick-style endpoint rule: odd runs cancel under reversal; only even sticks of adjacent decisions contribute. It gives a balance constraint and search diagnostic for Chan–Pak counts, not their eventual realization.

For completeness the covariance in the uniformly initialized walk is also explicit. Sum over k>0 even and 1≤c≤min(k/2,n−k), multiplying
```
[(n)_(k+c) / (2^c c!)] binom(k/2−1,c−1)
```
(the number of such forests) by the square of the coefficient above and by (1−2k/binom(n,2))^t. The forest factor orders a composition of k/2, chooses ordered distinct vertex labels, and divides by component order and reversals.

## The sign, 1/12, and the signed CM comparison

In the nine-clock excursion, the internal multiplier is −1/2 and the duration, after entry, is geometric with exit probability 1/3. Thus the signed partner contrast after forgetting duration is (1/2)(1/3)/(1+(2/3)/2)=1/8; its named event converts that to 1/12. Replacing the multiplier by its absolute value would instead give a gap of 1/6. This is an ordinary absolutely convergent geometric average, not zeta regularization. The parallel to the tournament is retaining the signed eigenvalue under compression.

There is another precise sign-and-correction calculation for the user's ±100 and π prompt. At the CM discriminants −19 and −163, let M=96 and 640320 respectively, N=M³+744 and X=e^(π sqrt(D)). The [class invariants of Kaltofen–Yui](https://kaltofen.math.ncsu.edu/bibliography/91/KaYui91.pdf#page=19) give j=−M³. Since q=−1/X, the standard [j expansion](https://people.mpim-bonn.mpg.de/zagier/files/tex/TracesSingModuli/fulltext.pdf#page=1) implies
```
log X = log N −196884/N² +21493760/N³ + O(N^−4).
```
Indeed N=X+196884/X−21493760/X²+O(X^−3), which can be inverted near infinity. The symmetric century pair obeys
```
log(N−100)+log(N+100)−2log N = log(1−10000/N²).
```
Consequently adding 196884/10000 times that centered read to log N cancels the entire N^−2 term, leaving the explicit next correction +21493760/N³; divide by sqrt(D) to convert to π. This is a comparison of exact signed corrections, not evidence for a common arithmetic origin with the tournament or an explanation of modular prime residues.

## Finite checks

Direct enumeration of all 240 two-faces gave exactly the 24 rainbow faces above, with no adjacent free pair. Separately, build H directly by testing every ordered Hamilton path, then apply the discrete Walsh transform on the full tournament cube. This matched every coefficient on n=2,3,4,5 (1,098 coefficient comparisons); the respective nonzero support sizes were 1,4,13,91. These checks are independent of the even-component counting argument.
