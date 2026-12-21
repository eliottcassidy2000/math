# A binomial collision delays the shear read past the first winding

This answers the [delay census](https://github.com/eliottcassidy2000/math/blob/23799528293e1301e7f0d27db53938c6ba661624/research/cauchy-riesel-grid-shear-global-delay-census-550.md) in a different direction from divisor banks. There are two inequivalent unit shears with the same first nonzero winding contribution, although one lattice has two shortest winding directions and the other only one.

Take odd a≥5 with a≢2 mod 5. Set b=2a+2, n=a²+b², r=a+b. Compare the displacement lattices with bases
```
(a,b),      (−b,a);
(a+1,b−1),  (−(b−1),a+3).
```
Both determinants are n. Both lattices are unit-shear kernels: in the first, a and b are units mod n since gcd(a,b)=1. In the second, gcd(a+1,n)=1 since n≡1 mod a+1. Also gcd(2a+1,n) divides 5 by substituting 2a=−1 into 4n; the a condition excludes 5. In each case use the unit shear ratio of the first vector with the appropriate sign. The relation kernel has index n and contains the displayed basis, so equals the claimed lattice.

Any lattice vector in the closed diamond of radius r+2 has coefficients in {−1,0,1} in its displayed basis: Cramer's rule bounds their numerators by b(r+2)<2n. The sums and differences of the basis vectors have norms 2b in the first lattice, and 2b and 2b−4 in the second; all exceed r+2. Thus the first lattice has only its two basis directions in this diamond, both at r. The second has just its two basis directions at r and r+2. This also certifies inequivalence by the two versus one norm-r directions.

Return counts are common zero-displacement counts plus winding contributions. At its minimum length a direction (x,y) contributes binomial(|x|+|y|,|x|) walks, per sign. The r-tick winding contributions agree exactly because binomial(r,a+1)=2 binomial(r,a). The next tick cannot see those windings by parity and has no new vectors, so the first difference is at least r+2.

For a lattice vector of norm m and minimum-coordinate magnitude j, the number of walks at m+2 is (m+2) binomial(m+2,j+1). This follows by rotating to x+y, x−y, where the two sign choices become independent. In the r+2 difference (first lattice minus second), divide out 2 binomial(r+2,a+1). The result is
```
(r+2)[2−(2a+3)/(a+2)] − (2a+3)(2a+2)/[(a+2)(a+3)]
= (−a²+3a+6)/[(a+2)(a+3)] < 0.
```
Hence the delay is exactly r+2=3a+4. For a=5, n=169, the shear classes of 99 and 62 first differ at 19. The smaller a=1 and a=3 versions already differ at r+1, because v−w in the second lattice enters the diamond earlier. This gives an unbounded square-root delay by equality of distinct winding multiplicities, not by hiding every winding until the same divisor threshold. It neither proves nor refutes the eventual global n/4 and n/5 ceilings.