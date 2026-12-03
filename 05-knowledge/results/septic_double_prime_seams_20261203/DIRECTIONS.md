# Seven, eight and nine in the same arithmetic object

At parameter 11 the seven-primary obstruction group is the plane \(V=\mathbf F_7^2\). It has **seven** scalars, **eight** one-dimensional subspaces, and **nine** scalar orbits when the origin is included. This gives an actual occurrence of the ordered triple \((7,8,9)\) from one operation. Its nine orbits yield nine distinct splitting fields: the sextic field of the zero torsor and eight fields of degree 42. At \(t=2\cdot65537\) the calculation of \(\Sha(B_t)[7]\) gives another plane with the same construction. [Descent at eleven](SHA.md) · [Descent at the Fermat double](MATRIX.md)

## Exact reconstruction with three pooled root counts

Index the eight septic fields at eleven by 000 through 111 in any order. For each of the three bit positions form the disjoint union of the **four** septic root sets whose index has that bit set. At good primes count residue-field roots in each union, with the four polynomial components kept marked. The cardinalities recover the following information.

| Frobenius action | Three readings |
|---|---|
| Identity | \((28,28,28)\) |
| Nonzero translation | Seven times the three bits of the unique split septic |
| Multiplier different from one | \((4,4,4)\) |

For a nonzero translation the only roots defined over the residue field belong to its single annihilator direction. This proves the middle row, including the all-zero record when direction 000 splits. An identity fixes every sheet, and a nonidentity scalar fixes one address on each septic. Among tests counting the roots of an **unweighted union of distinct components**, three is optimal even allowing later tests to depend on earlier answers: each query has only two possible outputs on the eight nonzero translation directions. The magnitude of the nonzero translation within its direction is lost, precisely as under scalar conjugacy. At nonidentity slope, the additional extension degrees 7, 8 and 9 distinguish the multiplier order by the [return table](SEPTIC.md). This permits recovery of the cycle-type information on every sheet system.

![Split septic directions at a translation prime](directions.png)

Here a finite label \(j\) denotes the septic of \(u\eta^j\) and \(\infty\) that of \(\eta\). Each of the eight colors covers six nonzero vectors. The one remaining cell is the identity. Reproduce with `python3 plot_directions.py` with Matplotlib installed.

## Where the simple group of order 168 acts

At eleven the nondegenerate Cassels–Tate pairing equips the two-dimensional obstruction group with an alternating symplectic form. After a choice of generator of its value group and a basis, the form is a nonzero multiple of determinant. The linear isometries are therefore \(\mathrm{SL}_2(7)\). On the eight projective directions their kernel is \(\{I,-I\}\), giving the faithful simple group \(\mathrm{PSL}_2(7)\) of order **168**. Equivalently any linear basis change induces an automorphism of the joint affine address group by acting contragrediently on its translations and fixing the scalar multiplier. The symplectic basis changes induce the indicated order-168 permutations of the eight field labels. The individual splitting fields are normal over \(\mathbf Q\), so actual rational Galois automorphisms preserve each field setwise. The larger permutation symmetry belongs to the abstract paired group with its eight directions. [The pairing calculation](SHA.md) · [Determinant orientations and their doubled tournament chart](../bsd_fair_torsion_sheet_circuits_20261203/README.md)

## The quantitative form in higher dimension

**PROVED.** At any nonsingular parameter let \(d=\dim\operatorname{Sel}_{\psi}(B_t)\). Its entire collection of marked seven-covers has a joint address action
\[
 \mathbf F_7^d\rtimes\mathbf F_7^\times
\]
on the \(d\) coordinates of a basis, where the common multiplier acts by scalars. The nonzero classes give exactly \((7^d-1)/6\) distinct degree-42 splitting fields, one per projective direction. At a common good prime acting by a nonzero translation, precisely \((7^{d-1}-1)/6\) of those fields split completely and the other \(7^{d-1}\) septics are irreducible. The translation case requires \(d\ge1\). The zero class has the common sextic splitting field.

Indeed the columns of [the residue matrix](MATRIX.md) represent norm-one elements of \(K\), and their independent Selmer combinations remain independent over \(K(\zeta_7)\) since this extension over \(K\) has degree six. Kummer theory supplies every translation in the dual of the class space. The global multiplier has all six values and acts by scalar multiplication. The splitting field of a nonzero functional is the fixed field of its translation hyperplane in this joint action. Distinct hyperplanes give distinct fields; each field has degree \(6\cdot7\). For nonzero translation vector \(v\), its annihilating functionals form a subspace of dimension \(d-1\), proving the count. The genus-one representatives of these Selmer classes are everywhere locally soluble. Distinct fields can still map to the same underlying unmarked genus-one torsor when rational points contribute to the Kummer image.

For uniform integer \(2\le t\le X\), the number of distinct degree-42 fields arising this way is at least \((\log X)^{(\log 7)/2-\eta}\) with probability tending to one for every fixed \(\eta>0\). This follows by exponentiating the proved lower bound on \(d\). The original golden field occurs in a set of parameter density zero: its nonzero classes differ just by scalars, since their common splitting field has a unique translation line in the dual class space (equivalently restrict to the sextic multiplier field and apply Kummer theory). This is a concrete sense in which the number of available symmetry structures grows while a particular prescribed structure is usually missing.

The historical PPVW threshold-nine pair has a different pair of underlying objects. Its distinguishing measurements are \((3,3)\) and \((1,4)\) under the two image-size probes. At the two nine-path metagraph nodes, both permutation groups are trivial, while their mod-three Pfaffian supports have sizes five and three. These specify exactly which observations distinguish the repeated label in each setting. [Torsion reconstruction](TORSION.md) · [Five-site Pfaffians](../ramanujan_ogg_torsion_flags_20261203/README.md)

## How the two doubled switch primes meet the example at eleven

**PROVED.** The three parameter values \(11,2\cdot233,2\cdot65537\) each give eight degree-42 splitting fields attached to actual classes killed by seven in their respective Tate–Shafarevich groups. Each pair of these sets of eight has exactly one member in common, the original golden field. Their three degree-294 composita intersect pairwise in that degree-42 field, and their full compositum has degree **14,406**.

Indeed take as a global basis of radical classes the unit \(u\) and three norm-one ratios \(g_j=\alpha_j/\bar\alpha_j\) with
\[
 \alpha_1=4+\sqrt5,\qquad \alpha_2=6+\sqrt5,\qquad
 \alpha_3=187\phi-98.
\]
Their respective norms are \(11,31,-43691\). The three ratios have separate nonzero valuation pairs at these split primes, so together with the unit they are independent. The computed Selmer planes are exactly \(\langle u,g_j\rangle\), and the rank-zero proofs identify them with actual obstruction classes. The translation group of the joint extension is \(\mathbf F_7^4\), with common scalar group of order six. A plane compositum sees the translation coordinates on its own two generators. The kernels fixing any two such composita generate the hyperplane killing the coordinate on \(u\); this proves the asserted intersection. The joint degree is \(6\cdot7^4\). There are **22** distinct septic splitting fields in the union of the three lists and **400** in their full projective span. The remaining 378 combine generators across the three parameters; no realization of those mixed classes on any particular curve is asserted. [The first plane](SHA.md) · [The plane at twice 233](DOUBLE233.md) · [The plane at twice 65537](MATRIX.md)

At common good primes of multiplier one, the four translation coordinates are uniform under Chebotarev for scalar-invariant events. If the golden septic is irreducible, each list has one completely split **nongolden** field. The three winners are independent and uniform among the seven possibilities in their respective lists: conditioning on any fixed nonzero coordinate on \(u\), the other three coordinates are uniform and independent and each winner determines their corresponding ratio. If the golden septic splits, all lists contain this split member and the number of lists splitting in full is binomial with parameters \(3,1/7\). This gives precise joint predictions for the two doubled primes even though the two elliptic curves have different conductors.
