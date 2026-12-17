# Exceptional shift mass for any fixed number of prime patterns

The [two-pattern overlap law](https://github.com/eliottcassidy2000/math/blob/deb9f0b301f30bfb620c35ed835ab56eb33a14c7/research/hardy-littlewood-shift-exceptional-mass-exact-overlap-constant.md) extends to any fixed number r>=2 of marked patterns. The exponent is the **maximum total overlap**, not the sum of separately maximized pair overlaps. This gives the exact model cost of discarding a sparse set of multidimensional shifts in higher prime-tuple estimates.

Fix nonempty admissible finite offset sets A_0,...,A_(r−1). Set K=sum_i |A_i| and d=r−1. Set h_0=0, and let
    m = K − min_(h∈Z^d) | union_i (A_i+h_i) |.
For a prime p let L_p be the maximum over h mod p of the K-dimensional local factor (1−ν_p(h)/p)/(1−1/p)^K. Define S(h) by the K-dimensional singular series, putting it zero on all exact-overlap hyperplanes. For E⊂{1,...,X}^d with |E|=N>=1, write δ=N/X^d. Uniformly as δ->0,
    max_(|E|=N) sum_(h∈E) S(h)
      ~ N · exp(mγ) · product_p[L_p(1−1/p)^m] · [log log(1/δ)]^m.
For r copies of the same pattern A, this is N·S(A)·exp((r−1)|A|γ)·[log log(1/δ)]^((r−1)|A|). In particular three shifted twin pairs give exponent four, not six from counting each pair overlap separately.

## Why the large-prime maximum is the same as the integer maximum

For p larger than a constant depending on the fixed patterns, no pattern has an internal collision mod p. Any particular collision pattern between different copies is a system h_i−h_j=c with constants c drawn from their fixed offset differences. It is solvable over the integers iff its signed sum vanishes on each fundamental cycle of the graph of those constraints. Fundamental cycle lengths and constants are bounded independently of p. Hence for sufficiently large p, a collision pattern feasible mod p has all its cycle sums zero over the integers as well. It can be realized over the integers by choosing a root translation in each connected component. Extra collisions do not weaken this conclusion about the maximum. Conversely an integer realization of maximum overlap is at least as merged mod p. Thus the maximum m agrees for all sufficiently large p. In particular L_p(1−1/p)^m=1+O(p^(−2)). At small primes the maxima are positive because one may align a missing residue of each admissible pattern with a single chosen residue.

This consistency test is related to the [tournament taper gain criterion](https://github.com/eliottcassidy2000/math/blob/82a969567b4d71ef71f0c100e11e45d4ca60bf07/research/hardy-littlewood-directed-window-holonomy-tournament.md): checking each pair separately does not ensure its chosen comparison can be realized around a cycle.

## Upper bound

Let R=log(1/δ)·log log(1/δ), and y be a sufficiently large fixed multiple of R. The product up to y is bounded by product L_p, asymptotic by [Mertens' product theorem](https://arxiv.org/abs/1809.04888) to the asserted constant times (log y)^m. The generic product beyond y differs from one by O(1/y). After dividing by that generic product, a local excess beyond y is <=m/(p−K) and occurs only if p divides one of finitely many nonzero forms h_i−h_j−c.

For each such form F and each squarefree divider q<=X+O(1), fixing all but one coordinate gives at most X/q+1 possible values of the remaining coordinate; its coefficient is ±1 (also for F involving index zero). Hence the proportion of vectors at which q divides a nonzero F is O(1/q). The same nonnegative squarefree divisor expansion as in the [two-pattern proof](https://github.com/eliottcassidy2000/math/blob/deb9f0b301f30bfb620c35ed835ab56eb33a14c7/research/hardy-littlewood-shift-exceptional-mass-exact-overlap-constant.md), with Hölder over all forms, bounds the R-th moment of the residual tail by O(1). An additional Hölder inequality over E costs δ^(−1/R)O(1)^(1/R)=1+o(1), preserving the constant.

## Lower bound

Take y_0=c log(1/δ) for small fixed c. Chebyshev's bound puts its primorial P at most δ^(−1/(2d))<=sqrt(X). Choose at each p<=y_0 a full vector of maximizing residues and combine all coordinates by CRT. The resulting grid in the shift box has (1+o(1))(X/P)^d points, with only O((X/P)^(d−1)) on any one exact-overlap hyperplane. For small δ there are more than N nondegenerate points remaining, since P^d<=δ^(−1/2). Pick N of them. They attain all small-prime maxima, and the large-prime tail is at least its generic value 1−O(1/y_0). Finally log y_0~log log(1/δ).

This determines singular-series mass, not frequency of actual tuples. It supplements the [parallel-quadruple Hardy–Littlewood reduction](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md); the required shifted prime cancellation is still open.
