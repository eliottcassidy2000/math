# The top m−1 Smith losses of a complete Hasse residue packet

For an odd prime p, v≥1 and 2≤m≤p, take p centers c+p^v u_a where the u_a are arbitrary integral lifts of the full residue field. Read the first m Hasse jets at each center for polynomials of degree <N=pm. The largest **m−1** exponents, in descending order, are exactly
```
v(N−1)−1, v(N−2)−1, ... , v(N−m+1)−1.
```
This strengthens the [worst-expense formula](https://github.com/eliottcassidy2000/math/blob/108140402a1dc559c38c67c568b38f7a5a081d4f/research/littlewood-witt-hasse-full-residue-packet-exact-one-digit-saving.md). It agrees with the [full wild two-jet result](https://github.com/eliottcassidy2000/math/blob/9ad2e39b4a4eb71b4746db13a7cf580e8f615f83/research/witt-full-residue-packet-first-jets-all-smith-exponents.md), where m−1=1. No tame hypothesis on the total degree or assumption on the higher lifts is used.

## Normalize the inverse

Translate c to zero and put P=p^v. In variable y=x/P take F(y)=product(y−u_a)=y^p−y+pG(y), with deg G≤p−1. Write
```
H_a(z)=F(u_a+z)/(z F'(u_a)),       q_(a,j)=[z^j] H_a(z)^(−m).
```
The normalized inverse column at center a and Hasse order b is
```
P^b · [F(y)/(y−u_a)]^m / F'(u_a)^m
    · (y−u_a)^b Σ_(j<m−b) q_(a,j)(y−u_a)^j .
```
Here P^b converts a unit x-jet to its y-jet, as in the [reciprocal reconstruction](https://github.com/eliottcassidy2000/math/blob/53f515782d0b5340119f6da34ace1978a887a402/research/riemann-witt-multicenter-hasse-worst-loss-local-reciprocals.md). Returning to x multiplies row degree k of this inverse by P^(−k).

Consider the top m−1 rows k=N−1−t, 0≤t≤m−2. Every normalized entry is divisible by p: for b>0 this follows from P^b, and for b=0 the relevant q_(a,j) all have j≥1 and are divisible by p. The lower rows are at least integral before the divisors P^k. Hence for a size-r minor with r≤m−1 the minimum valuation is bounded below by the sum of the first r row valuations 1−v(N−1−t); even at v=1 no lower row improves this bound. It remains to see that the normalized top r rows, each divided by p, have full rank mod p on the b=0 columns.

## Distinct degrees give all the extremal minors

Mod p, the top coefficients of [F(y)/(y−u_a)]^m agree with those of y^(p−1)m (1−a/y)^(−m) for all drops ≤m−2: the correction from y^p−y first enters at a drop of p−1. Also F'(u_a)^m is a constant unit mod p. Thus, writing j=m−1−ℓ, the contribution of q_(a,j)/p to normalized row t is its product by binom(t,ℓ)a^(t−ℓ), up to that same unit, for 0≤ℓ≤t.

For m<p the [first-order packet calculation](https://github.com/eliottcassidy2000/math/blob/108140402a1dc559c38c67c568b38f7a5a081d4f/research/littlewood-witt-hasse-full-residue-packet-exact-one-digit-saving.md) gives q_(a,j)/p as a polynomial in a of degree p−j−1, with leading coefficient m(−1)^j/(j+1). Thus the indicated normalized row t is evaluation of a polynomial of degree p−m+t, whose leading coefficient, up to a unit, is
```
m Σ_(ℓ=0)^t binom(t,ℓ) (−1)^(m−1−ℓ)/(m−ℓ)
 = m (−1)^(m−1+t) t!/[m(m−1)…(m−t)] .
```
This is a unit, using the elementary partial-fraction identity or integrating the binomial expansion of (1−z)^t. These row degrees strictly increase and stay below p. Evaluating at all p residues is injective on that range, so every initial collection of these rows is independent.

For m=p only the top coefficient q_(a,p−1)/p survives mod p, and it is a constant unit for every a; all lower positive coefficients of the reciprocal are divisible by p². Thus the same row calculation simply gives the independent monomials a^t. This also handles arbitrary lifts.

For each r≤m−1, choose the r value-report columns giving a unit minor after the indicated row divisions. The lower determinant bound is attained. Taking differences of the minimal inverse-minor valuations and changing sign gives the stated largest forward Smith losses. It does not determine the remaining factors.
