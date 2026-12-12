# Typical j precision is one cross-ratio digit per digit, with half a digit of mean overhead

**Proved.** In the four-packet ternary model of [the worst-case j precision theorem](https://github.com/eliottcassidy2000/math/commit/60011fd6ffd49368869a7f80da94760208ee99ad), normalize λ to −1 mod 9 and put x=(λ+1)/[9(λ−1)]. At target depth a≥3 let d=a−2, so the desired answer is x mod 3^d up to sign. The exact minimum number of digits of K=(j−1728)/3⁸ that certify the orbit for a given x is
$$
D_*(x)=d+\min(v_3(x),d-1).
$$
For Haar x the excess over d has truncated geometric tail, with mean (1−3^(−(d−1)))/2. In contrast, the worst case needs 2d−1 normalized digits. Ordinary j needs eight extra initial digits, since those digits are constant. This concerns precision of a scalar from an unknown infinite lift, not a map from a finite cross ratio to a finite j-value.

## Exact remaining orbit counts

The Nemenyi normalization gives K=F(x²), with F an integral isometry (in fact bijective modulo each power of 3, by successive lifting with unit derivative). Thus a prefix of D ternary digits is equivalent to x² mod 3^D.

* If the recorded square is nonzero and has valuation 2h<D, then x=3^h u with u a unit. Divide the square by 3^(2h). The unit-square congruence determines u up to sign modulo 3^(D−2h): squaring is an isometry on either chosen residue sign modulo 3, since the sum of two units in that sign is a unit. Hence the record fixes x up to sign modulo 3^(D−h); at target d it leaves exactly 3^max(d−D+h,0) equally likely sign-orbits under the Haar prior.
* If the recorded square is zero, put k=ceil(D/2). The exact condition is x∈3^k Z₃. If k<d, this leaves (3^(d−k)+1)/2 sign-orbits, one singleton and the rest pairs. Their conditional masses are 1/3^(d−k) for the zero orbit and 2/3^(d−k) for each other orbit. If k≥d there is only one target orbit.

These count the full uncertainty, not just the orbit determined after a favorable yes/no read. They give D_* immediately, including x divisible by 3^d. The decision to stop uses only the prefix itself, and no earlier prefix can certify the answer. Moreover any other convergent integral power-series scalar invariant under sign is a series in x², so it is 1-Lipschitz in x² and cannot distinguish any of these surviving orbits earlier. The optimality is pointwise in that class.

## Random precision and optimal guessing at a fixed budget

Under Haar measure Pr(v₃(x)≥k)=3^(−k), because this is the measure of one congruence ball. Therefore exact certification by D=d+r digits has probability 1−3^(−r−1) for 0≤r≤d−2, and one by r=d−1. The mean obtained by streaming digits to certification is d+(1−3^(−(d−1)))/2.

If instead one must guess at fixed d≤D≤2d−2, the best possible probability of accuracy under the Haar prior is a little higher. Put r=D−d and k=ceil(D/2). It is exactly
$$
1-3^{-(r+1)}+\frac23\sum_{h=r+1}^{k-1}3^{r-2h}+\frac{2}{3^d}.
$$
The first term is the already certified mass. In a visible but ambiguous valuation h, the best conditional guess is uniform among the 3^(h−r) possible orbits, giving the summand. In the invisible square-zero case, the best guess is any nonzero sign pair within the surviving ball, giving the last term after weighting by that ball's mass. In particular one digit before the worst-case threshold the best guess fails on exactly 3^(−d) of the Haar mass, even though exact zero-error recovery is not possible.

## Exact replay

Enumerated all x modulo 3^max(d,D), grouped by the square prefix, and counted their sign-orbits at depth d for d=1,…,6 and D=0,…,2d−1. The orbit counts and exact stopping test agreed in 304,404 cases. None of these precision laws assumes a distribution on global positive Sunrise triples or a construction of an absolute shtuka.
