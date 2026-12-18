# Exact three-sector Witt count throughout the first positive threshold band

This extends [Heraclitus's single-sector normal form](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md) to a simultaneous intersection. Riemann's [first-tail slice](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ee8024b46efd4ea8bc2de6cfc03d20d8ef27661f/sources/riemann-original-witt-simultaneous-first-tail-three-sector.md) treats the smallest positive cut below weighted degree 2p. The band proved here allows three independently chosen cuts, every weighted degree, all powers of the first-tail variables, and both second-tail variables.

Fix odd prime p, length three and exponent e=2 (so p>2). Keep the three original sectors of [M34780](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M34780.lean#L14-L37), and only their exponent-two [M01690 tests](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M01690.lean#L15-L37). Put the raw cuts at real numbers 0<h_i<=p, i=0,1,2 (Lean's normalized cuts are h_i/p²). Set r_i=ceil(h_i/2). The exact Hilbert series below uses integral weighted degree, with the three digit weights 1,p,p².

## One common chart

In sector-adapted variables the raw orders of U_0,U_1,U_2 are 2,p,0 and those of the untouched slot are zero. The first cancellation has old order 2p², so it cannot alter threshold membership at any h_i<=p: equivalently, in the cited no-cancellation basis every term containing the raised coordinate, together with all terms in its ordinary expansion, already lies above the cut. The sector ideal is exactly (U_0^r_i,U_1). Write x,y for head digits, a,b for first tails and c,d for second tails. The first two ideals are (x^r0,a) and (y^r1,b); the third is ((x+y)^r2,a+b+C_p(x,y)), with C_p the homogeneous Witt addition carry of degree p. Split that carry into C_x+C_y by assigning each monomial to a side whose exponent is at least (p+1)/2. The homogeneous triangular change a'=a+C_x,b'=b+C_y leaves the first two ideals unchanged, since r_i<=(p+1)/2, and straightens the third to ((x+y)^r2,a'+b'). Neither second tail is changed. This is stronger than merely factoring x+y out of the carry: the same change handles all three powers and every allowed threshold.

## Counting

Use z for the weighted degree, write F=(1-z^(p²))^-2 for the free second-tail factor, and work first in R=K[x,y,a',b']. Let A_i=(1-z^r_i)/((1-z)^2(1-z^p)), the series of each individual quotient. Put B=(1-z^r0)(1-z^r1)/(1-z)^2. Write b_j=[z^j]B, with b_j=0 for j<0. Then the series of the carrier passing all three tests is
```
F * ( 1/((1-z)^2(1-z^p)^2)
      - A_0 - A_1 - A_2 + B
      + (1-z^r2)(1-z^(r0+r1))/(1-z)^2
      + z^p sum_j max(0,b_j-b_(j-r2)) z^j ).
```

Proof: the first two ideals use disjoint variables, so their intersection is their product. Use the two-ideal exact sequence twice, first for the two axes and then for their product and the shear. The axis sum quotient has series B. In the shear quotient eliminate b'=-a' and impose (x+y)^r2. The product of the two axis ideals imposes x^r0 y^r1, a'x^r0, a'y^r1, (a')². At a'-degree zero the binary quotient is the regular sequence (x+y)^r2, x^r0y^r1, giving the complete-intersection term. At a'-degree one it is the binary quotient by x^r0,y^r1,(x+y)^r2. There are no higher a' terms in this particular overlap quotient.

Here is why the rank in that last binary quotient is characteristic-safe. In K[x,y]/(x^r0,y^r1) the socle degree is s=r0+r1−2<=p−1. Between complementary degrees i and s−i (i<=s/2), multiplication by (x+y)^(s−2i) has matrix binom(m,L+j−k), where m=s−2i, L is the difference of the smallest x-exponents in the two standard bases, and 0<=L<=m. For matrix size n the binomial determinant is the product, over j=0,...,n−1, of (m+j)!j! / ((L+j)!(m−L+j)!). This follows by the usual binomial row elimination (or determinant condensation with the size-one binomial as base). All factorial arguments are at most m+n−1<=s. The determinant is nonzero modulo p. Multiplication by any intermediate power is then injective when the source and target degrees sum to at most s, by factoring the complementary-degree map; when their sum is at least s it is surjective by the perfect monomial pairing in complementary degrees. Therefore the degree-j cokernel has dimension max(0,b_j-b_(j-r2)), exactly as claimed.

At p=5 and raw cuts (5,5,5), the first nonzero degree is 9, with two directions rather than the single head-only direction; degrees 9 through 14 have dimensions 2,5,8,11,17,23. At the smallest cuts one recovers the degree-(p+1) first-tail determinant. The independent [finite replay](../04-computation/witt-depth-three-three-sector-low-cut-replay.js) builds the third-chart matrices directly on monomials that pass the first two tests and checks the formula in 62,168 bidegrees over p=3,5,7,11,13. The factor from both second tails is formal and free.

## Scope

A total-degree cutoff can be imposed by summing the series. The formula also applies on homogeneous slices where both separate slot caps are redundant (e.g. total degree no larger than either slot cap). The straightening does not in general preserve the two separate slot caps when active. Simultaneous higher exponents or cuts beyond this band, and the full coupled certificate, remain open in this calculation. No new Lean build or arithmetic theorem is claimed.
