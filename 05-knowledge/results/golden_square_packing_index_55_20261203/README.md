# Why 5 and 11 really assemble 55 in the golden square-packing model

The positive Fibonacci–triangular overlaps are \(1,3,21,55\) ([Luo Ming's theorem](https://www.fq.math.ca/Scanned/27-2/ming.pdf)). In the golden lattice model, they are **not** four equivalent sizes: 1 and 55 are possible indices of sublattices preserved by the golden step; 3 and 21 are not. Moreover the index-55 lattice is literally the intersection of the old index-11 contact lattice and an index-5 square lattice, and supports an exact 7-by-7 packing.

## 1. Intersect the 4-return and 5-return contact lattices

Use \(Q=\begin{pmatrix}0&1\\1&1\end{pmatrix}\), multiplication by \(\phi\) in the basis \(1,\phi\). Its powers have Fibonacci entries, trace \(L_k\) at step \(k\), determinant \((-1)^k\). The [earlier golden packing note](../golden_eleven_third_gap_wheel_20261203/) identified the contact lattice \((4I-Q)\mathbb Z^2=(Q^5-I)\mathbb Z^2\); the factor \(I+2Q\) in \(Q^5-I=(4I-Q)(I+2Q)\) is unimodular.

* \(Q^4-I=\begin{pmatrix}1&3\\3&4\end{pmatrix}\) has determinant \(-5\). Its image lattice is \(x+3y=0\bmod5\), with orthogonal basis \((2,1),(-1,2)\).
* \(Q^5-I=\begin{pmatrix}2&5\\5&7\end{pmatrix}\) has determinant \(-11\). Its image lattice is \(x+4y=0\bmod11\), with basis \((3,2),(-1,3)\).
* The intersection has index \(5\cdot11=55\), by the two independent congruences. It is \(x+48y=0\bmod55\), or \(x-7y=0\bmod55\). A basis is \((7,1),(-6,7)\). It is also the product image \((Q^4-I)(Q^5-I)\mathbb Z^2\): the matrices commute and the determinant gives the same index as the intersection.

The common quotient is \(\mathbb Z/55\) and \(Q\) acts by multiplication by 48, with exact order \(\mathrm{lcm}(4,5)=20\). This is a joint code for two different lattice quotients, not a claim that one point has both exact periods in the same quotient. Since \(F_{2k}=F_kL_k\), the index is also \(F_{10}=F_5L_5=5\cdot11\). It is special to this pair of clocks that \(F_5\) is the 4-return index; this identity is not claimed for arbitrary steps.

## 2. A checkable square packing, and six unused cells

For integer lattice centers the maximum side length for axis-aligned squares with disjoint interiors is the least nonzero sup-norm of a lattice vector. In the three charts it is respectively 2, 3 and 7. Each equality follows by checking the displayed small congruence below that radius and then using the first basis vector. The respective square areas per fundamental region are \(4/5,9/11,49/55\). These sides are optimal even among other integer center lattices of the corresponding index: the shortest sup-norm is integral, and the next larger integer side would exceed the covolume in area.

For index 55, a square of side seven can be represented by the \(7\times7\) grid of unit-cell lower corners. Their addresses \(x-7y\) for \(0\le x,y\le6\) give every integer from \(-42\) through 6, once. Modulo 55 this leaves exactly **six consecutive unused addresses**, 7 through 12. No empty axis-aligned 2-by-2 block fits: its residues would be \(s,s+1,s-7,s-6\), which do not fit in that six-residue interval. Thus an additional axis-aligned square with side larger than one cannot fit in the complement, even if its corners need not be integral: its interior would meet all four unit cells of some adjacent 2-by-2 block. This is a packing obstruction in this periodic model, not a claim about rotated squares or the unrestricted square-packing optimum.

## 3. The other rail and the exact obstruction at 3 and 21

Let \(R\) be the quarter-turn of the ambient integer plane. Since \(Q\) is symmetric and has determinant \(-1\), \(RQR^{-1}=-Q^{-1}\). For odd \(k\), the quarter-turn takes \((Q^k-I)\mathbb Z^2\) to \((Q^k+I)\mathbb Z^2\). At \(k=5\) it takes the \(x+4y\bmod11\) chart to \(x+8y\bmod11\), and their intersection is \(11\mathbb Z^2\): indeed \(Q^{10}-I=11Q^5\). Quarter-turn also takes the index-55 chart to \(x+8y=0\bmod55\). These are the only two \(Q\)-invariant sublattices of index 55: the quotient has squarefree order and is cyclic, \(Q\) acts by a scalar solving \(\lambda^2-\lambda-1=0\bmod55\), and the only solutions are 8 and 48. For each scalar the quotient projection is determined up to a unit by the image of the first basis vector, since \(Qe_1=e_2\).

For the same reason, a cyclic quotient of order 3 or 7 would require a root of \(x^2-x-1\) modulo that prime. There is no root in either field. An index-21 stable lattice would give both such quotients via reduction on its cyclic order-21 quotient, so it too is impossible. The doubling identities explain the asymmetry: \(3=F_2L_2\) and \(21=F_4L_4=3\cdot7\), but there are no stable area-\(3\) or area-\(7\) charts to assemble. At 55 both factor charts do exist. This does not reprove Luo's Fibonacci/triangular theorem; it sorts its four outputs by an additional geometric condition.

## 4. Exact carryover to the tournament language, with a limitation

The order-20 step on the 55 addresses cannot preserve a tournament: its involution would exchange some pair and reverse that pair's orientation. Its fourth power, multiplication by 36, has order five and can preserve a translation-invariant tournament. It has five fixed addresses and ten length-five orbits. On nonzero differences that gives four singleton orbits and ten five-orbits. Negation pairs these 14 orbits freely, so there are exactly \(2^7=128\) orientation rules invariant under translation and this order-five golden step, before isomorphism. Each such tournament has at least the semidirect product of order \(55\cdot5=275\) acting, so its Hamiltonian path count is divisible by 275 (a path fixes all vertices if it is fixed as an ordered list). Thus the 55-address packing does not itself realize Hamiltonian count 55 by this invariant encoding.

Finally, the same 55 is \(T_{10}\) and occurs as \(57-2\) in the Moore spectral arithmetic. The [21-leg triangle note](../two_21_leg_triangles_hexagonal_pell_20261203/) explains why \(4T_{10}=220\) is an even leg. The congruence lattice above explains 55 by a different mechanism, \(5\cdot11\), without identifying 55 packing addresses with actual Moore neighbors.

[Exact replay](audit.js) verifies both lattice maps, the allowable roots, the packing radii, the holes, and the two finite orbit lists.
