# How many offset repairs survive a growing prime wheel?

The [Hall obstruction](https://github.com/eliottcassidy2000/math/blob/1be8cd66101e02d15aaf00788fe532a21a20dde2/research/gilbreath-quadratic-block-repair-optimal-switch-rate.md) detects a simultaneous veto on a fixed prime bank. For a fixed quadratic and fixed offsets, the growing wheel has an explicit full distribution: the proportion of residues with at least one repair is of order 1/log z, the proportion with exactly two is of order 1/(log z)^2, and so on. A typical wheel residue that can be repaired has just one surviving choice.

Fix an integral quadratic F with nonzero leading coefficient and a finite nonempty set of distinct integer offsets E. Assume all F+e are irreducible over Q. Use all primes p≤z except a fixed finite set B containing 2, the prime divisors of the leading coefficient, discriminants and nonzero differences of offsets, and all p≤2|E|. In a uniform residue class i modulo this wheel, let X_z count offsets e for which no wheel prime divides F(i)+e. The fixed exclusions only change the constants, and avoid any local obstruction that forces a constant to vanish.

For each nonempty subset S of E let χ_e be its shifted quadratic discriminant character. Define positive constants by
```
C_S = lim_(z→∞) (log z)^|S| product_(p≤z,p∉B) (1−sum_(e∈S)(1+χ_e(p))/p).
```
Then for 1≤j≤|E|,
```
Pr(X_z=j) ~ ((sum_(|S|=j) C_S)/(log z)^j),
Pr(X_z=0) = 1−(sum_e C_{ {e} })/log z+o(1/log z).
```
In particular, conditionally on any repair surviving, the unique surviving offset is asymptotically distributed with weights proportional to the singleton constants. This is a statement about CRT periods, not actual prime endpoints or a uniform estimate on short index intervals.

## Proof and the correlation constant

At a good prime the root sets for distinct offsets are disjoint: a common root would make p divide their difference. Their cardinalities are 1+χ_e(p). Therefore the probability that *every* member of S survives is exactly the finite product defining C_S, without any assumption on independence of the quadratic characters across offsets. Factor each local term against `(1−1/p)^|S| product_(e∈S)(1−χ_e(p)/p)`; the quotient is 1+O_E(p^(−2)) and positive. The remaining factors converge after the usual Mertens normalization, with each nonprincipal Dirichlet factor tending to the reciprocal of L(1,χ_e). This can also be read from the prime-residue class [Mertens theorem](https://doi.org/10.1016/0022-314X(74)90032-8). Thus the limiting constants are positive and computable as this absolutely convergent correction times the ordinary and Dirichlet factors, omitting B throughout. Summing all j-subset joint probabilities gives the j-th binomial moment of X_z. Larger subsets contribute only at higher orders, so inversion gives the theorem.

The leading two-offset correlation is not independent:
```
C_{e,f}/(C_e C_f) =
 product_(p∉B) (1−(r_e(p)+r_f(p))/p)/[(1−r_e(p)/p)(1−r_f(p)/p)] < 1.
```
It is positive and strictly below one: every factor is at most one, and primes simultaneously 1 modulo the character conductors give factors strictly below one. The sign comes from the very same capacity-one exclusion underlying Hall's condition. The argument still works when the two quadratic characters are *identical*; it is disjointness of the roots, not independence of splitting fields, that gives this sign.

A reducible offset can be added if its discriminant is nonzero square: its root density is 2 at every good prime and costs two powers of log z rather than one in subset survival. The displayed exact-j law uses the all-irreducible case for its simple equal costs.
