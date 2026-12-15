# Exact Witt lifts of both pencil layers in the complementary-core bank

**PROVED over W(F_q).** In the [complementary-pencil construction](https://github.com/eliottcassidy2000/math/blob/5c74c2cdcf280256e5cb4583431a47fb8c220f48/research/heraclitus_witt_complementary_core_pencils_and_critical_pairs_20261215.md), both pencils, every pencil/pencil intersection, and all graph/pencil intersections across the two banks can be lifted exactly at all precisions, simultaneously. This uses a multiplier chosen as an exact reciprocal of a marked direction. Naively choosing Teichmüller multipliers can already fail mod 4. Cross-bank graph/graph **line intersections** are not asserted to lift.

Let R=W(F_q) and O=W(F_(q³)); choose split direct summands C,X,Y in R⁵ of ranks one, two, and two lifting the residue decomposition. Fix generators for C and choose arbitrary primitive lifts u_r for each marked projective direction r in X, and likewise for Y. The marked pencil lines are C⊕Ru_r (inside C+X), and their counterparts in C+Y. Each pair of distinct lines in one or both pencils meets exactly in C: distinct residue directions in the same free plane have unit determinant, and directions from different planes lie in disjoint summands.

For the bank with domain X identify C+Y with O and embed X as a free direct summand of O as in the residue cubic construction. A line is the graph of multiplication by a lift a of its named residue multiplier ā. For nonzero ā, its projected residue map to Y is singular iff āX contains C in the residue field. Then exactly one marked projective direction r of X maps into C. If its prescribed lift u_r maps into O as a unit u, take
~~~text
a = c/u
~~~
with c any lift of ā·ū, in the prescribed core line inside O. This is well-defined because u reduces to nonzero. It makes the exact graph vector (u_r,c) lie on the **prescribed** opposite pencil line. The graph projection onto X is injective, so the intersection with that pencil is exactly R(u_r,c); at every precision the same vector generates the intersection. For all other pencil lines, reduction has no shared point, hence the stacked frame has a unit full minor and the lift is disjoint even at truncated precision. If ā has nonsingular crossed projection, this argument handles every opposite pencil line without restricting its chosen lift. For ā=0 choose a=0: its graph contains each exact direction u_r and realizes all its residue incidences with the opposite pencil.

Apply the same construction in the reverse bank. If a fixed good finite register (g,f) is prescribed, lift g invertibly and f linearly and pull the desired pencil directions back along that chosen lift before doing the reverse-bank construction. The transformation fixes both pencil planes as sets and acts on directions by its quotient action. Distinct multipliers in one bank still differ by a unit, so their graphs have trivial intersection over the ring and at all finite precisions. A good residue register keeps all line **labels** distinct even integrally. The construction does not make cross-bank graph lines with a shared residue point share an integral point; those comparisons require additional marked compatibility.

## Exact Teichmüller failure

Over R=Z₂ take O=R[t]/(t³+t²+1), C=R·1, and the embedded X=R·t+R·t². Put u=t+t² and choose the residue multiplier (u mod 2)⁻¹. Over O/(4) the Teichmüller lift [ū] is u⁸, since the principal units mod 4 have exponent two and the residue units have order seven. Reducing the polynomial gives
~~~text
[ū] = 2+3t+3t²
[ū]⁻¹ = t+2t²
[ū]⁻¹·(t+t²) = 3+2t  (mod 4).
~~~
The nonzero constant coefficient 2 in [ū] shows that the lifted X does not contain [ū] times any unit of R, so the Teichmüller graph has no primitive intersection with the opposite pencil over the named direction, already mod 4. Multiplying by u⁻¹ instead of [ū]⁻¹ puts the image exactly in C. This does not rely on changing the pencil or the residue label.

Compare the [cubic inverse normal basis](https://github.com/eliottcassidy2000/math/blob/6649f434005d6f7e239136dc2a8d12298cdd3163/research/project11_irreducible_cubic_odd_board_inverse_normal_basis_and_digit_ranks_20261215.md): inversion is again applied to a named cubic element, but here its higher digits enforce a prescribed module intersection, not a normal basis or a Frobenius-invariant common donor. The [quotient saturation crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1401301dfa13171dc48dc118a42e86e8e397d2d8/sources/heraclitus-project11-quotient-interval-exact-saturation-defect-20261215.md) gives a different kernel correction and warns why equal residue data alone cannot settle the integral comparison.
