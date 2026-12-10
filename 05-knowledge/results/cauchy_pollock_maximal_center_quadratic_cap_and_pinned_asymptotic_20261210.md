# Pollock’s maximal-total window: a quadratic cap and a sharp pinned count

2026-12-10 · cauchy

This concerns a restricted representation model, not a proof or disproof of [five-tetrahedral universality](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral). It sharpens the [fixed-center height-slot bound](pollock_five_uniform_cutoff_minor_mass_center_limits_20261209.md), and is distinct from the [center-averaged critical balance lower bound](cauchy_pollock_center_averaged_collision_energy_20261210.md).

Let F(u)=(u³−u)/6 for integer u≥1. Write B_C(Y) for the number of distinct D in 0<D≤Y that admit five indices with sum exactly 5C and sum of values 5F(C)+D. Write B_C^pin(Y) when one index is required to equal C. Put W=Y/C and suppose W→∞, W≤C/2.

1. **Quadratic fixed-center cap.** Uniformly in this range,
$$B_C(Y)\le \frac{\pi^2}{60\sqrt5}W^2+O(W^{3/2}).$$
For Y=floor(C²/2), at most \(\pi^2/(120\sqrt5)+o(1)=0.036782\ldots+o(1)\) of the target window can use total 5C. Since total 5C+1 already costs at least C(C+1)/2 in height, at least **96.32% asymptotically** of the entire window requires total <5C if representable at all. More precisely its lower limit is at least \(1-\pi^2/(120\sqrt5)\). In any subquadratic window Y=o(C²), the corresponding lower limit is 1.
2. **Sharp pinned spectrum.** If also \(Y\le C^{5/3}\), then
$$B_C^{\rm pin}(Y)=\frac{\pi}{36}(2W)^{3/2}
 +O\!\left(W^{7/6}(\log(2W))^{35}\right).$$
The same asymptotic holds if all five indices must be distinct. In this range, for every \(\epsilon>0\), the unrestricted fixed-center count is \(\gg_\epsilon W^{2-\epsilon}\), also with distinct indices. The five-slot result thus has exponent two, but the exact leading constant for its distinct heights is not established.

## 1. The lattice, not the count of possible cubic heights

Write \(u_i=C+d_i,\ \sum d_i=0\). Then
\[
 D=CK+J,\quad K=\tfrac12\sum d_i^2,\quad J=\tfrac16\sum d_i^3,\qquad
 |J|\le K^{3/2}/\sqrt{10}.
\]
The last bound is the [inherited sharp spherical inequality](pollock_five_slot_mixed_phase_20261208/README.md); it also applies to four deviations with a fifth fixed at zero. Because \(d_i\ge1-C\), we also have \(J\ge -(C-1)K/3\), so \(D\le Y\) forces \(K\le 3Y/(2C+1)\). Use the spherical inequality once more on this bound. The tuples with \(0<D\le Y\) are sandwiched between the punctured balls
\[
 K\le W-O(W^{3/2}/C),\qquad K\le W+O(W^{3/2}/C)
\]
with suitable absolute constants, and all coordinates of these balls yield \(u_i\ge1\) for large C. The expression is positive for nonzero tuples in these balls. Indeed the preceding global inequality already gives \(D\ge(2C+1)K/3\) when \(u_i\ge1\). Since W≤C/2, these radius changes are O(1) in Euclidean norm.

For r deviations summing to zero the lattice with basis \(e_i-e_r\) has Gram determinant r and covolume \(\sqrt r\). Counting its points in a ball of radius \(\sqrt{2W}+O(1)\) by a bounded fundamental domain gives volume divided by \(\sqrt r\), up to \(O(W^{(r-2)/2})\). For r=5 divide the generic ordered count by 120; tuples with any equality lie on finitely many proper hyperplanes and already cost only \(O(W^{3/2})\). The resulting unordered count is \(\pi^2 W^2/(60\sqrt5)+O(W^{3/2})\). Distinct heights cannot outnumber these tuples. Balancing the integer indices minimizes \(\sum F(u_i)\) at fixed total, by monotonicity of its first differences. At total 5C+1 the minimum is \(4F(C)+F(C+1)\), and higher totals can only increase this minimum. This proves the window claim, even allowing zero tetrahedral terms via u=1.

## 2. One pinned coordinate removes the unknown five-variable diagonal problem

For \(Y\le C^{5/3}\) the sharper upper bound on K gives \(\max |J|\le (1+o(1))C/\sqrt{10}\). Thus \(|J-J'|<C\) for any two tuples in the window. Equality of \(CK+J\) and \(CK'+J'\) forces \(K=K'\) (K is integral because the sum of deviations is even), then \(J=J'\). This is a genuine integer separation of neighboring quadratic shells.

If one deviation is zero, remove one such zero. The remaining four are zero-sum, and their power sums of degrees 2 and 3 determine the height at fixed C. An off-diagonal collision gives two different multisets of four with equal first three power sums. Put \(R\asymp \sqrt W\). Translate the two four-tuples jointly by every integer t from 2R to 3R (rounding and enlarging R to bound all coordinates). The resulting positive tuples lie in [1,O(R)], remain off-diagonal, and their first sum 4t determines t. Thus each centered off-diagonal pair generates \(\gg R\) different positive off-diagonal pairs.

[The Vaughan–Wooley four-variable estimate, recalled in the introduction of their 1997 paper](https://www.math.purdue.edu/~twooley/publ/1997%20svmt.pdf) bounds the four-slot off-diagonal count by \(O(R^{10/3}(\log(2R))^{35})\). Dividing by R leaves \(O(R^{7/3}(\log(2R))^{35})\) possible centered pairs. Losing no more than that many unordered tuples to collisions, the three-dimensional volume \((4\pi/3)(2W)^{3/2}\), divided by covolume 2 and by 24, gives the asserted asymptotic. Removing equal coordinates and further zeros also costs only \(O(W)\).

For all five coordinates, apply the same translation argument to [Wooley’s cubic main conjecture bound](https://arxiv.org/abs/1401.3150) \(J_{5,3}(O(R))\ll_\epsilon R^{5+\epsilon}\), without a diagonal asymptotic. The full centered equality energy is \(O_\epsilon(R^{4+\epsilon})\). There are \(\asymp R^4\) ordered distinct-coordinate tuples, so Cauchy–Schwarz yields \(\gg_\epsilon W^{2-\epsilon}\) heights. A strong five-slot diagonal estimate, rather than this bound on the whole moment, would give an exact leading constant throughout the same shell-separated regime. We do not use it here.

## Fresh research connections

- [June relation-lattice covolume](https://github.com/eliottcassidy2000/math/commit/be8f5ad52935fed6a80db68a5ecb1c6e8310d7db) suggested using the full zero-sum lattice's actual volume normalization rather than metric spread alone.
- [October projected-cube ellipsoid repair](https://github.com/eliottcassidy2000/math/commit/e992d4902693884f291c04546f921f2e021fd4bd) suggested retaining determinant factors under the change to independent coordinates. Its one-pair optimization does not transfer to the cubic height map.
- [November Hurwitz and octavian shells](https://github.com/eliottcassidy2000/math/commit/ee2156d518fc5cb6f13c7926012e319ec3b85677) separates an ambient norm shell from the algebraic powers read on it. Here the quadratic shell and cubic height must remain distinct; the exact pinned count removes, rather than assumes away, shell collisions.

The seminar's rank census for an allowed Frobenius support suggested isolating exactly which equality class the observable tests. The finite-field Pollock decoder results concern a different sampling model; no transfer to integer coverage was assumed.
