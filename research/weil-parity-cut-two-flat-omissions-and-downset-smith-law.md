# Two-flat Smith erasures: intersection direction matters even when the flats miss

Begin with the full parity bank on d free binary signs, with one report coordinate for each nonzero address. Its Smith spectrum has 2^(d−1−j) with multiplicity binom(d,j) for j=0,…,d−1. The [single-flat deletion law](https://github.com/eliottcassidy2000/math/blob/8ce11e43142726bf179c19ec465cad983ed26bd1/research/cauchy-parity-cut-affine-flat-omissions-full-smith-spectrum.md) gives the removed factors from one parallel family. Here is an exact law for deleting the union of **two** affine flats F₀,F₁, each missing the zero address.

Let their dimensions be a,b and let their direction spaces intersect in dimension c. Define
```
u_j = binom(a,j) + binom(b,j) − binom(c,j).
```
Use zero for out-of-range binomial coefficients.

- If the flats intersect, remove u_j factors of order 2^(d−1−j) for every j.
- If the flats are disjoint, remove the same u_j factors and also binom(c,j) factors of order 2^(d−2−j) for every j.

Unit factors count as lost rank slots. Thus even two disjoint flats of the same dimensions and with the same number of erased addresses need not give the same residual Smith spectrum.

## Proof in the common integral register

Use the [affine-equivariant cokernel coordinates](https://github.com/eliottcassidy2000/math/blob/3b1b5d9747b76adaab2a67a12412301181d2a45a/research/hardy-parity-cut-affine-flat-erasure-smith-binomial-law.md): coordinate A⊂[d] has order 2^(d−1−|A|) and erasing a physical address adds its Boolean monomial evaluation vector (with complemented address conventions). Affine changes transport these vectors by an integral group automorphism, not just by a change of binary rank. We normalize the whole set of actual deleted addresses, and do not remove a new address if its normalized image is zero.

If the flats intersect, move a common point to zero and choose a basis for the two direction spaces starting from their intersection, extending separately in each. The union is now two coordinate subcubes. More generally, **any** set of actual deleted addresses affinely equivalent to a Boolean downset removes one factor 2^(d−1−|A|) per support A in that downset. Every monomial indexed outside the downset evaluates identically zero there. Inside it, the unweighted incidence A⊆X gives a unitriangular square matrix, so the relations remove precisely the indicated coordinate generators. In the union of the two subcubes the number of supports of size j is u_j.

If the flats do not intersect, their relative translation is outside the sum of the two direction spaces. Choose this translation as an extra basis vector z; the flats are now U at z=0 and V at z=1, with U,V coordinate subcubes in the remaining variables and c common directions. Apply Möbius inversion **separately within each flat** to its evaluation relations. For each A supported on U the relation is e_A. For each A supported on V the relation is e_A+e_(A∪{z}). All such pairs of coordinate labels are disjoint as A varies. If only one relation appears, it kills the larger factor at A (where the coefficient is a unit); if the sum relates it to the lower factor, its former order relation is automatic on the latter. If both relations appear, both coordinates are removed. Thus one removes the large factor for every A in the union and the small factor for A in the common directions, yielding the formula. Coordinate factors outside these pairs are not affected. The all-flat assumptions ensure all counted orders correspond to existing rank slots.

## Six-sign examples

Each of the first three cases erases eight addresses, two disjoint affine planes both avoiding zero:

| Intersection of the direction planes | Factors removed |
|---|---|
| dimension 0 | 32 once, 16 five times, 8 twice |
| dimension 1 | 32 once, 16 four times, 8 three times |
| dimension 2 (parallel planes) | 32 once, 16 three times, 8 three times, 4 once |

For intersecting planes with common line, six addresses are erased and the losses are 32 once, 16 three times and 8 twice. I checked all four directly by minimum-valuation integer elimination modulo 64 on the original 0/1 parity matrices. The distinct-direction case is not an affine three-flat, although it deletes the same number of physical report coordinates as a three-flat.

The [marked transversal hierarchy](https://github.com/eliottcassidy2000/math/blob/8a666241a69015e5ce8fd2da11bbd80605266be5/research/project-zeros-transversal-hypergraph-parity-smith-simplex.md) also retains named lower faces before stripping mixed terms. The [quadratic carry obstruction](https://github.com/eliottcassidy2000/math/blob/f283a40b4c9acbd3ac1cb59c507b71f690bc4b40/05-knowledge/results/binary_affine_read_smith_quadratic_carry_obstruction_erdos_20261211.md) warns not to extrapolate from binary ranks for arbitrary nonlinear omitted sets. The present block diagonalization handles two flats and the indicated downsets integrally; it does not cover arbitrary address erasures, source errors, or global descent.
