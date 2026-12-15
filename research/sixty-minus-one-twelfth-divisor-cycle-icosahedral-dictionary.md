# The divisor box, cycle spectrum, and the two meanings of 60

Start from the [marked p,p³,p²qr divisor comparison](https://github.com/eliottcassidy2000/math/commit/8bc3d1c905825978fd34774080e67aea75c12241) and [the folded p²qr divisor plane](https://github.com/eliottcassidy2000/math/commit/ea44263007b02dc5052521b4346844794bf6e033). There is an exact bridge through **second moments**, even though several other equal numbers here have different reasons.

## One identity gives the ramp variance and the inverse cycle spectrum

Let n=∏ p_i^a_i and U be a uniformly chosen divisor of n. Its independent exponent coordinates are uniform on 0,…,a_i. Set q_i=a_i+1 and let L_q=2I−S−S^(-1) for cyclic shift S on q sites, including the double two-site edge at q=2. Its inverse on constant-orthogonal vectors has trace
```
Tr L_q^+ = Σ_(j=1)^(q−1) (4 sin²(πj/q))^(-1) = (q²−1)/12.
```
These are degree-two cycles, including the Moore odd cycles when q is odd. The discrete Fourier coefficient of the centered ramp j−(q−1)/2 at frequency k≠0, with 1/q normalization, is −1/(1−exp(−2πik/q)). Parseval therefore identifies the trace with the ramp variance. In particular
```
E[(log U − (log n)/2)²] = Σ_i (log p_i)² Tr L_(q_i)^+.
p       gives  (log p)²/4.
p³      gives  5(log p)²/4.
p²qr    gives  (2/3)(log p)² + ((log q)²+(log r)²)/4.
```
Here p,q,r denote distinct primes in the last line. The full signed law, not just the variance, is preserved by applying divisor complementation to each exponent ramp.

The constant −1/12 is not an independent coincidence in this bridge. For F(t)=e^t/(1−e^t)^2, the Laurent expansion at zero is t^-2−1/12+O(t²). The latter constant is ζ(−1), equivalently −B₂/2 ([DLMF §25.6](https://dlmf.nist.gov/25.6)). The exact roots-of-unity filter, by summing geometric series for Re t<0, is
```
Σ_(j=0)^(q−1) F(t+2πij/q) = q² F(qt).
```
For j≠0 the constant on the left is −(4 sin²(πj/q))^(-1). Thus subtracting the singular constant and comparing the two sides gives precisely the finite cycle trace. This is an equality of Laurent coefficients, not a claim about convergence of 1+2+3+….

## The same kernel can be summed over the icosahedral axes

The orientation-preserving spherical (2,3,5) triangle group has 60 elements: one reflection triangle occupies relative area (1/2+1/3+1/5−1)/4=1/120 of the sphere, and orientation-preserving elements are half the full reflection group. The group is A₅. It has, respectively, 15, 10, 6 unoriented axes with cyclic stabilizer orders 2,3,5, counted from opposite edge midpoints, face centers, and vertices of the icosahedron. Its binary lift in SU₂ has order 120. The cyclic lift of each axis subgroup has order 4,6,10 respectively, and every noncentral element belongs to a unique such axis. They overlap only in ±I. Thus, for this 2D complex representation, the sum of the inverse nonidentity determinants is exactly
```
Σ_(g≠I) det(I−g)^(-1)
 = 1/4 + 15(Tr L_4^+−1/4) + 10(Tr L_6^+−1/4) + 6(Tr L_10^+−1/4)
 = 1079/12.
```
The term 1/4 is the one actual element −I. In the three trace terms the same central element has been removed rather than counted in every axis. This is an exact group-theoretic use of the same spectral kernel as the divisor box.

Another group-theoretic −1/12 is the virtual Euler characteristic of SL₂(Z). The [Bass–Serre presentation](https://www.math.uni-bonn.de/people/schwede/character_orbispace.pdf#page=38) is C4 *_(C2) C6; the vertex reciprocals minus the edge reciprocal give 1/4+1/6−1/2=−1/12. This is a different construction than the finite cyclic trace, and it is not the ordinary rational Euler characteristic of the classifying space.

## Which 60 is actually forced?

* The seven-sheet orientation stock requires 60 by the [stock-lattice theorem](https://github.com/eliottcassidy2000/math/blob/2c5691d43c8186d5060c968bc562b454d5b02f71/research/deck-orientation-seven-sheet-sharp-stock-multiplier-sixty.md): the divisibility constraints are 3,4,5 and their lcm is attainable.
* The spherical group has 60 elements by triangle area, but its element-order lcm is only lcm(2,3,5)=30. So equating the two 60s as periods would be wrong. A true period-60 object on the group side is the **binary** lift, with element-order lcm lcm(4,6,10)=60; its order is then 120 rather than 60.
* The generating graph connects the cutoffs without erasing what is measured: cyclic Fourier trace measures second moments, virtual Euler characteristic weights stabilizers, and positive deck packing measures the feasible denominators.

The neighboring finite-cutoff claims remain separate. The [seven-octahedral tail](https://github.com/eliottcassidy2000/math/blob/3fe2d99b5eacf64aae9cfa7ba5832e7bdce1a3a6/research/pollock-octahedral-sharp-discrete-crossing-cutoffs.md) improves by paying the exact offset at a two-tail crossing, not by using an icosahedral period. The [Fermat hypotenuse theorem](https://github.com/eliottcassidy2000/math/blob/40caef0339cf5c93e2d32228a17d2c00d818dc84/05-knowledge/results/fermat_bott_simplex_pollock_20261209.md) needs a second actual primitive triangle to certify compositeness. Any fixed finite prime clock is incapable of giving a permanent cutoff alone: a prime that divides a Fermat number has the required exact order of 2 at just one Fermat index. A finite collection of primes therefore only rules out finitely many indices, whatever its group symmetry.
