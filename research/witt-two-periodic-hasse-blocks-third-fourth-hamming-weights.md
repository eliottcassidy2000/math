# Two periodic Hasse blocks: exact third and fourth generalized weights

Let Q=p^d, s=p^r with 1≤r<d, and evaluate f(x,x^Q) over K=F_(Q²) with bidegree ≤(s−1,s−1), as in the [second-weight calculation](https://github.com/eliottcassidy2000/math/blob/e3837469c18999524c0e4d2de2e7ba98e9619a1b/research/witt-two-periodic-hasse-blocks-second-hamming-weight.md). The next two exact weights are
```
d₃ = Q² − (s−2)(Q+1) − 1,
d₄ = Q² − (s−2)(Q+1).
```
Thus after the large jump from one to two directions, the third and fourth directions each force precisely one extra live site. Moreover **every extremizer in dimensions three and four has a common Frobenius-symmetric factor of bidegree (s−2,s−2)**. This does not claim its zero set must consist of norm fibers.

## Choose the test pair only after removing the common factor

For an entire subspace V of dimension 3 or 4, let G be its gcd, with bidegree (a,b). Put D=gcd(G,G*) for the involution that swaps variables and applies the Q-power to coefficients. It is symmetric up to a scalar and has bidegree (u,u). Its evaluated zero set has at most u(Q+1) sites. As in the second-weight argument, graph zeros of G not in D cost at most (a−u)²+(b−u)² by the coprime intersection of G/D and its involute.

For zeros outside G, use two coprime polynomials in V/G. They exist over the algebraic closure: fix a nonzero member F, and for each of its finitely many irreducible factors, the subspace of members divisible by that factor is proper because the total gcd is one. An infinite field is not covered by a finite union of proper linear subspaces. The chosen second member can be a linear combination over that field, since it still vanishes at every common graph zero. This gives at most 2(s−1−a)(s−1−b) additional sites by intersection on P¹×P¹.

Put v=s−1−u. The total upper bound is u(Q+1)+2v², by the same elementary quadratic inequality as before. Here v≥1 since v=0 would give at most one independent polynomial.

If v≥2, the upper bound is **strictly less** than (s−2)(Q+1). Indeed this is equivalent to 2v²<(v−1)(Q+1). For v≥3 use Q≥2s≥2(v+1), giving the strict inequality. For v=2 we have s≥3 and Q≥8 (the first possible powers of an odd prime give Q≥9), so 8<Q+1. Thus an extremizer in either dimension must have v=1.

## The last block is exactly the four-dimensional square

When v=1, divide the space by D. The resulting space has bidegree ≤(1,1). The evaluations at any two distinct sites of this four-dimensional space are independent, already on the monomials 1 and X. A three-dimensional subspace can therefore have at most one common graph zero, and a four-dimensional subspace contains the constant and has none. This proves the sharper bounds on top of the at most (s−2)(Q+1) sites from D.

For attainment use D=∏_(j=1)^(s−2)(XY−c_j), for distinct nonzero c_j in F_Q, so its graph zeros fill s−2 disjoint norm fibers. For dimension three choose the hyperplane of residual (1,1) polynomials vanishing at one named site outside the fibers. For dimension four take the full residual square. At Q=9,s=3, the first four weights are 61,69,70,71.

The extra common-factor constraint is a result about subspaces of local lift directions. It does not extend the local comparison across primes.
