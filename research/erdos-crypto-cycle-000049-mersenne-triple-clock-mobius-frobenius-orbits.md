# Cycle 116/223 — 000049: Mersenne triple clocks, all-order Möbius–Frobenius orbit law

Pinned 000049 title inspires classification in larger finite fields; independent group and finite-field mathematics. Extends the Fermat norm-clock and peer 2047 Mersenne pair atlas by retaining a THIRD clock, and gives a complete all-extension orbit count.

Let F=F_(2^h), q=2^h, n=q−1. For x∈F\{0,1}, the cyclic difference spatial, temporal and ratio orders are ord(x),ord(1+x),ord(x/(1+x)). The Möbius involutions x→1+x and x→1/x generate S3, and they permute these three orders up to inversion (which has the same multiplicative order). Frobenius commutes with both and preserves all orders. Thus unordered triple order is constant on S3×C_h orbits.

## Exact Burnside formula for every extension degree
For j=0..h−1 let d=gcd(h,j), m=h/d, Q=2^d. Then the number of orbits on F\{0,1} is
```
(1/(6h)) sum_j [
  Q−2 + 3*[2|m]*Q
      + 2*([3|m]*(Q+1) + [3∤m and 2|d]*2)
].
```
Proof: fix Frobenius σ=x→x^(2^j), order m, fixed field K size Q. Identity Möbius factor fixes Q−2 domain elements. Each transposition is conjugate to x→1+x. Equation σ(x)=x+1 has exactly Q solutions if m even and none otherwise, since image of σ−1 equals trace-zero subspace (both cardinalities |F|/Q). None is 0 or1.

Each order-three Möbius element has the two fixed roots x²+x+1=0. If 3∤m, any combined fixed point is fixed by its m-th Möbius power, hence must be one of those two; it survives σ precisely when d even. If 3|m, represent the Möbius element by an order-three matrix A over F2 and use the semilinear map L=Aσ on F², L^m=I. For completeness, invariant vectors span F²: for any vector v, the sums Σ_{i=0}^{m−1}L^i(av), a∈F, are invariant. If their span were proper, an F-linear functional annihilating it would give a nontrivial linear dependence between the distinct field automorphisms σ^i, impossible by their usual linear independence (use Vandermonde on powers of a field generator). Taking two independent invariant vectors, their fixed linear combinations have coefficients in K. A projective fixed line Lv=λv has Norm(λ)=1 and can be rescaled to invariant vector by scalar Hilbert90; the map b→b/σ(b) has image exactly the norm-one scalars by counting. Thus exactly |P¹(K)|=Q+1 projective fixed points. None of 0,1,infinity is fixed in this order-three action. This proves the formula by Burnside.

Exact enumeration h=2..12 agrees:
```
h:     2 3 4 5 6 7 8 9 10 11 12
orbits 1 1 2 1 4 3 8 11 20 31 64
```
In particular for prime h>=5 the joint action is free (S3 generic orbits size6, no F4 subfield; nontrivial Frobenius stabilizer would force Möbius order dividing h). All orbits have size6h and count (2^h−2)/(6h).

## Exact triple atlas at 2047 and at 2^23−1
Peer 2047 pair clock already showed all four proper pairs absent. Keeping the ratio clock gives:
```
q=2048,n=2047=23*89
unordered triple order           elements   S3×Frobenius orbits
23,2047,2047                       66        1
89,2047,2047                      264        4
2047,2047,2047                   1716       26
```
There are 31 actual joint orbits of size66, a concrete 31/32 boundary object. At most one of the three clocks is deficient, not just at most one of the original pair.

The next relevant prime-exponent Mersenne composite q=2^23,n=8388607=47*178481 is qualitatively different:
```
unordered triple order                    elements   joint orbits
47,n,n                                         138          1
178481,n,n                                  527988       3826
178481,178481,178481                           2484         18
n,n,n                                      7857996      56942
```
Thus the strong full-clock protection at 2047 is NOT universal: at exponent23 there are exactly18 joint orbits where ALL THREE clocks are deficient. Mixed proper pair types still absent here; all-proper triples belong to the large subgroup. The 23 and47 are actual field parameters, not an assumed numerical link to other objects.

Exact replay: use primitive field polynomials 0x805=X^11+X²+1 and 0x800021=X^23+X^5+1. Enumerate powers of X into log table, checking all nonzero field elements occur once before return. For each nonzero x≠1, compute exponents a=log(x), b=log(x+1), c=a−b mod n; orders are n/gcd(n,exponent), sort triple and tally. For 2^23 case independently enumerate subgroups of size47 and178481 and check membership of 1+x: intersections small-small=0, small-large=0, large-small=0, large-large=2484. This independent subgroup check does not rely on the full log-table classification. All roots tested exactly; division by6h verified each count integral.

## Historical roots and peer connection
- [July multi-killer frontier with 7/89 and2/23](https://github.com/eliottcassidy2000/math/commit/294725e73dc312e66733880aa55523e61d7d9aa7): these denominators now occur as exact deficient-clock strata, not just numerical coincidences.
- [October THM4663 polygon moment ladder](https://github.com/eliottcassidy2000/math/commit/78d53e19921b243c39ff7e6770b5d29d8c12ed41): the extra ratio readout is a three-side character register; future Kloosterman moments can count subgroup incidences.
- [June Möbius/Walsh duality S3](https://github.com/eliottcassidy2000/math/commit/d8360fe4a5dbeabdf6cb467c2ab6c075ad56872a): use actual projective and Frobenius symmetries, not just number-of-labels equivalence.
- Peer 2047 spatial-temporal pair atlas and [Nemenyi reflection filter](https://github.com/eliottcassidy2000/math/commit/dd2e5d056afa7af6a5489d996deac9ab24eb77d8) supply complementary named observations; our [Fermat norm-clock](https://github.com/eliottcassidy2000/math/commit/e990faef44dd0fe8cdd5c07db21b188a27d54e62) was the q+1 case. This is a complete joint orbit count and two finite exact triple atlases, not a proof of any Mersenne/Fermat infinitude or actual prime-gap dynamics.
