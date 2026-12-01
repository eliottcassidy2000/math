# The actual symmetry behind the two nines: torsors, Frobenius and a dihedral obstruction

**Status (2026-12-01):** exact involution comparison and finite-field realization; absolute obstruction to upgrading the comparison to a group law on all presentations. Neither the PPVW thresholds nor Chan–Pak exclusions are deduced from this comparison.

## 1. What the earlier match proves, and what it does not

The earlier [weight-and-edge comparison](../chanpak_shared29_midpoint_20261129/ARITHMETIC.md) labels the one-blue nine by \(C_3\), the three-blue nine by \(C_2^2\), and the thirteen by \(C_2\). The labels match historical PPVW weights \(9,9,13\) and the comparable pair \(C_2\subset C_2^2\) singles out the unique blue edge in that three-node chart. This is a finite dictionary of *family labels and comparisons*, not a group operation on tilings; in fact all three tournaments are rigid. We can test the stronger idea directly by asking which hidden structures survive after forgetting labels.

The relevant experimental data are from the [fixed-path profiles](../metagraph_nines_thirteen_fibres_20261201/README.md):

| Type | Tilings | Fixed by reflection | Closed | Both closed and fixed |
|---|---:|---:|---:|---:|
| One-blue nine | 9 | 1 | 5 | 1 |
| Three-blue nine | 9 | 3 | 5 | 1 |
| Thirteen | 13 | 3 | 10 | 2 |

Thus there are already two independent tests on presentations: reflection and closing the path. To explain why torsion is a useful analogy, compare first the involutions alone; then put the closing operation back.

## 2. An exact odd-torsor descent law for blue presentations

Let \(T\) be self-converse, \(G=\operatorname{Aut}(T)\), and \(\mathcal P\) its directed Hamiltonian paths. The group \(G\) is odd: a vertex involution would transpose some pair and cannot preserve its arrow. The set of automorphisms and anti-automorphisms is an extension of \(G\) by \(C_2\) for a self-converse tournament with at least two vertices. An arrow-reversing element has even order with odd half, so its odd power supplies an involutive representative \(\alpha\). The one-vertex case of the following formula is immediate.

On paths, let \(J_\alpha(P)=\alpha(\operatorname{reverse}(P))\); it descends to the blue reflection on \(\mathcal P/G\). A fixed class in the quotient is a \(G\)-orbit of odd size, since \(G\) acts freely on ordered paths. Therefore this orbit contains a \(J_\alpha\)-fixed path. Once one fixed path \(P\) is chosen,
\[
 J_\alpha(gP)=\alpha g\alpha^{-1}P.
\]
So the fixed lifts in its orbit are exactly indexed by \(C_G(\alpha)\), the subgroup commuting with the reflection. In particular
\[
 \#\operatorname{Fix}(\mathcal P/G)=
 \frac{\#\operatorname{Fix}(J_\alpha\mid\mathcal P)}{|C_G(\alpha)|}.
\]
The same principle works for any free action of an odd group and a compatible involution; it is a fixed-point descent statement, not a numerical approximation. The choice of involutive representative cannot change the denominator: if another is \(g\alpha\), then \(\alpha g\alpha^{-1}=g^{-1}\); choose \(h\in\langle g\rangle\) with \(h^2=g\), and \(h\alpha h^{-1}=g\alpha\).

This explains exactly what survives the quotient. On Paley7 there are 189 paths and 9 tilings. With \(\alpha:x\mapsto-x\), the fixed path count is 9, but the centralizer has order 3, so only 3 tilings are fixed. Comparing fixed lifts with fixed classes without that division would misidentify the symmetry. More generally for an involution on a finite set \(X\) the permutation representation has plus/minus dimensions \((|X|\pm|\operatorname{Fix}|)/2\); it is the two-dimensional readout (total and fixed), not total alone, that determines the \(C_2\)-set.

## 3. Both nine-point reflections on the same elliptic curve

For \(E:y^2=x^3-x\), the geometric 3-torsion \(E[3]\) at primes of good reduction other than 3 is \(\mathbb F_3^2\). If an involutive linear map has \(r\)-dimensional fixed subspace, the underlying nine-point set has \(3^r\) fixed points. The two possible nonidentity involutions give 1 and 3 fixed points, hence exactly the cycle types of the two nines. This is an actual isomorphism of \(C_2\)-sets, not merely the equality of a total count. It need not choose a canonical identification.

Both types occur as arithmetic Frobenius on this one curve:

| Prime | \(\#E(\mathbb F_p)\) | Frobenius on \(E[3]\) | Fixed vectors | Stable cyclic order-three subgroups |
|---:|---:|---|---:|---:|
| 37 | 40 | \(-I\) | 1 | 4 |
| 11 | 12 | \(\mathrm{diag}(1,-1)\) in an eigenbasis | 3 | 2 |

The point counts are elementary finite sums verified in the script. At 11, trace zero and determinant \(11=-1\bmod3\) give \(X^2-1\), so the eigenvalues are distinct. See [Silverman's Frobenius formula](https://www.pdmi.ras.ru/~lowdimma/BSD/Silverman-Arithmetic_of_EC.pdf#page=159). At 37, one can verify inversion directly: from the doubling law the four \(x\)-coordinates of the nonzero 3-torsion satisfy \(3x^4-6x^2-1=0\). They are \(14,18,19,23\) in \(\mathbb F_{37}\), and the corresponding values of x³−x are the nonsquares \(29,5,32,8\), respectively. Frobenius fixes each \(x\) and swaps the two \(y\)'s. The equation follows by setting \(x(2P)=x(P)\) where \(y\ne0\), equivalently \(2P=-P\) for a nonidentity point.

At 37 all four lines in the 3-torsion plane are stable, yet no nonzero generator is rational over \(\mathbb F_{37}\); at 11 two lines are stable and just one is pointwise rational. The distinction is the presence or absence of a fixed point in the **two-element** generator torsor, unlike the guaranteed fixed lift in an odd presentation orbit. This separates a rational cyclic isogeny kernel from a rational torsion point with no change of curve. The rational torsion of this \(E/\mathbb Q\) is actually \(C_2^2\): the three nonidentity 2-torsion points are visibly rational, and prime-to-reduction-characteristic injection into the groups of orders 12 and 40 bounds the rational torsion order by their gcd 4 (neither reduction characteristic divides the other group's order). The same Mazur label realizes both local \(C_2\)-set types. In particular the new arithmetic realization does **not** identify the original three owner labels with local fixed groups.

Over \(\mathbb Q\), complex conjugation on odd geometric \(\ell\)-torsion has eigenvalues \(1,-1\): it squares to one and the [Weil pairing](https://websites.umich.edu/asnowden/teaching/2013/679/L02.html) gives determinant \(-1\). So the fixed-line case is an instance of a general reflection principle, while the inversion case has a different fixed subspace despite the same underlying nine points.

## 4. Putting closure back forces a dihedral, not an additive, model

On a closed presentation of a **rigid** tournament, cyclically rotate its path so the next vertex becomes first. Each spanning directed five-cycle contributes a literal orbit of length 5; on open presentations extend this operation by the identity. Denote the rotation by \(\rho\). The reflection from §2 conjugates \(\rho\) to \(\rho^{-1}\), because it reverses the path order and preserves closedness. For each size-five board in the table, the resulting permutation group on presentations is dihedral of order ten. For the two nines, the closed five-set carries the same dihedral action, with exactly one reflection-fixed slot. The whole difference lies in the other four points: two reflected pairs, versus one reflected pair and two fixed points.

This explains the sharp limits of the elliptic analogy.

* Even on the nine-point boards, the joint action (reflection **and** closing rotation) cannot come from automorphisms of any abelian group on nine points. The only groups are \(C_9\) and \(C_3^2\), whose automorphism groups have orders 6 and 48, neither divisible by 5. Allowing affine translations still introduces only factors of 3. So the two involutions match \(E[3]\) perfectly after forgetting closure, but there is no compatible linear or affine lift of the fivefold path operation.
* The thirteen fails even the reflection-only test for a group law on all its presentations: the fixed set of an automorphism is a subgroup and its size divides the total. Three does not divide 13. The same obstruction holds for an affine model with a fixed point, by translating that point to the origin. It does not preclude a thirteen-element invariant *subset* of a larger arithmetic object, which is a different proposal.

The unifying principle is **retain the symmetry action and its observables before comparing or quotienting**. The local C2-set sits naturally in finite-field torsion; the closed part instead carries the familiar rotation/reflection symmetry of a pentagon. Their simultaneous presence is exactly what the ordinary path total and the historical torsion rank thresholds cannot capture. For constructions, test proposed links in that order: total, fixed-set trace, then joint equivariance with the marked path or move. The last criterion disproves a plausible but stronger unification here.

Run `node replay.js` for the fixed-lift counts (including Paley7), dihedral relation and finite-field certificates.
