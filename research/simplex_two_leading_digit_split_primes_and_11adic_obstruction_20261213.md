# Two simplex summands over split primes, and a persistent 11-adic obstruction

Extends the [uniform ternary simplex lift](https://github.com/eliottcassidy2000/math/commit/08c95688e4aea9084fce3863bb7270fc9286bf63). Write S_d(n)=binom(n,d) and d=2p^j for an odd prime p. Coverage refers to every residue modulo every power, with positive distinct indices allowed, not an archimedean size constraint.

**Exact results.**
- For p≡1 mod 4, *two* summands suffice and one never suffices, at every j≥0.
- For p=11, *three* summands are necessary and sufficient at every j≥0. For all j≥1 two terms miss exactly the classes 96 and 107 modulo 121; at other precision they may miss further classes.
- More generally for p≡3 mod 4 and j≥1, put H_a=sum_{i=1}^a 1/i in F_p for 0≤a<p, H={H_a}. Two terms cover all residues modulo p² if and only if H+H=F_p. If this fails, three terms are exactly optimal uniformly. When it succeeds it does not decide higher precision. The p=3 threshold in the preceding theorem is a concrete example of why higher precision is separate.

## The split gate and the universal three-term bound

In a chart n=p^j t+s, 0≤s<p^j, match numerator and denominator factors in their nonzero residue classes modulo p^j, normalizing their p-adic valuations. The two exceptional factors give binom(t,2). Thus
```
F_(j,s)(t)=binom(p^j t+s,2p^j)=binom(t,2) U_(j,s)(t),
U_(j,s)∈1+p Z_p[t].
```
For j=0 use F=binom(t,2) directly. Modulo p, F=(x²−1)/8 for x=2t−1, so one term misses residues. With two terms a target T asks x²+y²=8T+2. If p≡1 mod4, choose a square root i of −1 and set x+iy=1, x−iy=8T+2. This yields a solution not both zero, so one chart has nonzero derivative and lifts one digit at a time. For any odd p three terms work: set x3=1; the remaining two squares represent any residue because the square set and any translate of its negative both have size (p+1)/2. The third derivative is a unit so that variable pays for all higher digits. Independently large positive representatives realize distinct indices for each finite modulus.

## The harmonic read in the nonsplit case

For j≥1 and s=a p^(j−1)+r (0≤r<p^(j−1)), there is a coefficientwise congruence
```
F_(j,s)(t) ≡ binom(t,2)(1+2p H_a) (mod p²).
```
First reduce r to zero: the increment factors [(p^j t+a p^(j−1)+i)/(p^j t+a p^(j−1)−2p^j+i)] for 1≤i≤r are 1 modulo p² after both sides are divided by p^v_p(i), since v_p(i)≤j−2. Next reduce the simultaneous factor of p in top and bottom index until j=1. The ratio binom(pN,pK)/binom(N,K) is the quotient of products over K full nonmultiple blocks. Each block ∏_{u=1}^{p−1}(pi+u) is congruent to (p−1)! modulo p² by ∑u^(-1)=0 modulo p, so this ratio is 1 modulo p². These normalized unit-factor congruences also hold in the formal p-adic charts. Finally at j=1 the increment s=a adds the product of ratios (pt+i)/(p(t−2)+i)≡1+2pH_a, and binom(pt,2p) reduces to binom(t,2) by the same block calculation.

If p≡3 mod4, all target classes other than T=−1/4 modulo p have a nonsingular two-square representation and lift. In the exceptional class, x²+y²=0 forces x=y=0 modulo p, so both charts T terms have t≡1/2. Their triangular values are −1/8 modulo p², by completing the square. The possible sums in that class at the next precision are therefore exactly
```
−1/4 − (p/4)(H_a+H_b) mod p².
```
For p=11 the partial harmonic set is {0,1,3,7}; its pair sum omits exactly 5 and 9. Substitution in the last display gives the two unattainable classes 96 and 107. Note the 11-adic obstruction persists at every exponent j although the dimensions 2·3^j eventually need just two terms in the ternary case. For j=0 the singular sums are confined to −1/4 modulo p² (no nontrivial harmonic digit).

This is a split/nonsplit local criterion plus a second digit read, not a proof of global Pollock coverage.
