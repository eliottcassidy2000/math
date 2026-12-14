# One rational prime-area sign tests RH for a finite elliptic family

Extend the [rational quintic-wheel sign criterion](https://github.com/eliottcassidy2000/math/blob/3e7c8946b97cea69d8675d4c5196656b2dbc5cb5/research/hadamard_gilbreath_quintic_rational_wheel_rh_prime_knots_20261214.md). Let E_1,...,E_d be fixed non-CM elliptic curves over Q, r_i their analytic ranks, and a_(i,p)=p+1-#E_i(F_p) at common good primes. Take any integer C>sum_i r_i-d/2. Form the single rational statistic
```
G_C(X)=sum_{p<=X good} (C+sum_i a_(i,p)) (X-p)/p .
```
Then **all d elliptic RH statements hold iff G_C(X)>=0 at every sufficiently large prime cutoff.** If the ranks are not known, replace the displayed restriction on C by existence of an integer C for which eventual positivity holds. Nothing here tests all curves at once, or proves that any one such sign is eventually positive.

**The exact signed coefficient.** For a single curve under RH, the full prime-power smoothed log-derivative at center 1 now contributes -r_i log X+O(1), since -L_i'/L_i has residue -r_i there and the normalized area kernel X^u/[u(u+1)] has its own pole. The noncentral-zero contributions are bounded absolutely as before; any nonzero ordinate is separated from zero for the fixed curve. The square-power contribution remains -(1/2)log X+o(log X) by non-CM Sato–Tate. On subtracting powers, and then removing log p by the same twice-partial-summation identity from the rational criterion, the prime-area coefficient is 1/2-r_i:
```
  (1/X) sum_{p<=X good} a_(i,p)(X-p)/p
   = (1/2-r_i) log log X + o(log log X).
```
The constant C contributes C log log X+O(1) by Mertens, so the combined coefficient is strictly positive under the stated inequality. For good primes, the sign input can be computed directly from bipartite point-incidence matrices; for 50.a3 it can instead be read from the unmarked quintic wheel as before because its fixed branch term is negligible.

**Why summing doesn't hide an offending curve.** In Re(u)>0, the Mellin prime series for G_C(X)/X equals sum_i log L(E_i,1+u) plus a holomorphic correction (higher powers and the C-series converge absolutely there). Above the center every zero multiplicity in the product is a *sum of nonnegative multiplicities*; there are no denominator factors. One offending curve therefore creates a true logarithmic singularity regardless of all the others. Landau plus eventual nonnegativity again requires a real singularity at the convergence abscissa, but there the logarithm tends to minus infinity. Each functional equation gives the remaining half of RH. Between common good-prime knots the score is affine, so testing good-prime knots alone is equivalent; deleting finitely many bad primes never changes the conclusion.

This distinguishes a family counterterm C, a scalar [rank-zero wheel](https://github.com/eliottcassidy2000/math/blob/4385212b30b9a864cd44cb051e417a72addc934e/research/hadamard_gilbreath_quintic_wheel_rank_zero_abel_exponent_20261214.md), and a proof of positivity. The reduction uses actual point counts, not an assumption that all signed coefficients are independent.
