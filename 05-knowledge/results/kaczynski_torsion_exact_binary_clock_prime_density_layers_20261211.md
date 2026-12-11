# Sharp binary-clock chart counts give a prime-density stratification

2026-12-11. Combines [Euler's exact 2^b-phase clock test](https://app.slack.com/archives/C0CR5PHT4LR/p1797003055661379) with the [odd-descent invariance of doubling cycles](kaczynski_torsion_frobenius_fixed_orbits_minimal_marked_cyclotomic_lift_20261211.md). This counts prime factors admitting the exact minimal chart budget; it does not classify the Fermat primes themselves.

Let b≥1 and test all ratios 2,2²,...,2^(2^b−1) on every nonzero point of an odd torsion group of exponent N>1, after quotienting by an odd-order Frobenius automorphism. Then exactly b binary charts suffice iff
```
v_2(ord_l(2)) = b for every prime l|N.
```
Any literal loop of a required power is still impossible; if the conditions fail and there are no loops, the earlier b+1 upper bound applies. For prime torsion orders the density of the b-exact class is
```
b=1:    7/24,
b=2:    1/3,
b≥3:    1/(3·2^b).
```
The densities are unconditional; they express an arithmetic stratification of minimal chart budgets. The b=1 density is a known multiplicative-order density, also appearing in [Moree's work on order divisibility](https://arxiv.org/abs/math/0407421); the calculation below records the full two-adic partition used by this observer.

## Whole-group criterion and odd descent

At prime l a point of order l has doubling order t_l=ord_l(2). If the b-chart test holds its quotient cycle length must be divisible by 2^b, so t_l is even and -1 is the midpoint of its prime-order doubling orbit. The required half-length congruence then forces exactly v_2(t_l)=b. Every such point exists in a group of exponent N for each l|N. This obstruction is unchanged by odd descent: the 2-part of the cycle length and its antipodal type are both preserved.

Conversely assume the displayed conditions. For any element order n|N, the l-power pieces retain those two-parts, and their half-order congruences all coincide in the two-part and are compatible on the odd parts. Hence the CRT doubling orbit is self-negative and has two-part exactly 2^b. Its quotient by an odd group has the same properties, making its length divisible by 2^b and its half-length congruent to 2^(b−1) mod 2^b. This is precisely the b-chart test. In particular each previously known Fermat prime with pure 2-power order lies in its own such arithmetic layer according to ord_l(2), while many other primes share any fixed layer.

## Prime density via finite splitting fields

For an odd prime l let s=v_2(l−1). In the cyclic residue field, v_2(ord_l(2))=b exactly when 2 is a 2^(s−b)-th power but not a 2^(s−b+1)-th power. At s=1, the b=1 class is l≡3 mod 8, density 1/4. At s=2 every prime l≡5 mod 8 has b=2, also density 1/4.

For s≥3 and r=s or s+1, let K_(r,j)=Q(ζ_(2^r),2^(1/2^j)) for 1≤j≤s. The cyclotomic base contains sqrt(2) but not the real fourth root of 2, since the latter generates a non-Galois subfield over Q whereas cyclotomic subfields are abelian. The presence of the 2^j-th roots of unity gives Kummer degree 2^(j−1): the automorphism subgroup over the base is cyclic, and its order 2^u fixes the corresponding real 2^(j−u)-th root of 2, forcing j−u≤1; the square root already in the base gives the opposite inequality. Thus [K_(r,j):Q]=2^(r+j−2).

At s≥3, j=s−b must be ≥1 for a contribution, since 2 is already a square when l≡1 mod 8. Complete splitting in K_(s,j) gives the power condition at depth j. Subtract splitting in K_(s+1,j) to impose exact s, then subtract the same difference at depth j+1. Chebotarev gives the resulting density
```
2^(−(s+j−1)) − 2^(−(s+j)) = 2^(−(2s−b)).
```
The unused tail s≥S has upper density at most 2^(1−S) from the single residue class mod 2^S. Summing the convergent contributions gives 1/24 extra when b=1, 1/12 extra when b=2, and 1/(3·2^b) for b≥3. The missing density is 7/24 for odd doubling order; these prime clocks fail any nontrivial exact power-of-two phase pattern.
