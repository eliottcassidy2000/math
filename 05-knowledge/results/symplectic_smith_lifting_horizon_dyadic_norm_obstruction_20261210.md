# Smith lifting horizons and the dyadic norm obstruction for symplectic comparisons

**Proved over \(\mathbf Z_p\).** Take two free lattices with perfect alternating forms and actions of the same group by symplectic similitudes, with the same multiplier character. Let \(d\) be the largest exponent among the nonzero Smith invariants of the linear intertwiner equations. Then a finite isometry at level \(p^{r+d}\) always reduces at \(p^r\) to an integral isometry for odd \(p\). At two one extra digit suffices for \(r\ge2\), and two suffice at \(r=1\); these general bounds are sharp. At \(r\ge2\) the extra dyadic digit is governed by an explicit class in the reduced intertwiner centralizer. For a self-comparison in a sufficiently small principal congruence subgroup, the log reduces the exact lifting horizon to a different Smith invariant, on the symplectic Lie lattice.

This abstracts the [uniformizer Tate lifting phenomenon](tate_uniformizer_comparison_exact_lift_depth_20261210.md); it is not a Tate classification or an absolute-shtuka statement.

## 1. Linear lifting and the general isometry bound

Let the two actions be \(\rho_i\) and the lattices \(V_i\). Form the linear equations
\[
                             X\rho_1(g)-\rho_2(g)X=0.
\]
Even for an infinite group, the rows of these equations span a finitely generated submodule of the dual of the finite free matrix lattice. Take a finite generating set of rows and a Smith form over \(\mathbf Z_p\), writing its nonzero diagonal entries as units times \(p^{d_i}\). Put \(d=\max d_i\), or zero if no nonzero equations exist.

Any matrix satisfying the equations modulo \(p^S\), \(S>d\), agrees modulo \(p^{S-d}\) with a genuine integral intertwiner: in Smith coordinates delete the constrained coordinates, which already have divisibility at least \(S-d_i\). If the finite intertwiner is invertible and \(S-d\ge1\), the integral replacement \(X\) is invertible by reduction mod \(p\). This ordinary bound is sharp for self-comparisons at \(r\ge2\) whenever \(d>0\): \(I+p^{r-1}E\) in a constrained Smith direction of thickness \(d\) is an invertible finite solution at \(S=r+d-1\) with no exact lift reducing to it at \(r\).

Use \(*\) for the adjoint in the given pairings, respecting which lattice a map belongs to. Since \(\rho_i(g)^*=\lambda(g)\rho_i(g)^{-1}\) with the same \(\lambda\) for both lattices, the adjoint \(X^*\) is an intertwiner in the opposite direction. Thus \(Q=X^*X\) is a self-adjoint element of the integral centralizer \(\mathcal C=\operatorname{End}_{\rho_1}(V_1)\). If the original finite map was an isometry and the linear approximation agrees modulo \(p^a\), then \(Q\equiv I\bmod p^a\).

Correct the replacement by right multiplication by \(Q^{-1/2}\), using
\[
 Q^{-1/2}=\sum_{j\ge0}(-1)^j\binom{2j}{j}\frac{(Q-I)^j}{4^j}.
\]
The series is defined in the centralizer, self-adjoint, and its square is \(Q^{-1}\) by the formal scalar identity evaluated in the single element \(Q-I\). At odd \(p\) the coefficients are integral, so \(a\ge r\) suffices. At \(p=2\), \(a\ge\max(3,r+1)\) suffices: the first term after \(I\) is divisible by \(2^{a-1}\), the others by \(2^{j(a-2)+1}\); here \(\binom{2j}{j}\) is even for \(j\ge1\). These bounds give convergence and \(Q^{-1/2}\equiv I\bmod p^r\). Thus the required total levels are \(r+d\) at odd \(p\), \(r+d+1\) at two for \(r\ge2\), and \(d+3\) for \(r=1,p=2\).

## 2. The exact residual obstruction at two

Suppose an integral ordinary intertwiner \(X\) reduces to the desired isometry at level \(2^r\), with \(r\ge2\). Put \(E=(X^*X-I)/2^r\in\mathcal C\). There is an integral isometry congruent to \(X\) modulo \(2^r\) **if and only if**
\[
            \bar E\in
      \{\bar Z+\bar Z^*:\bar Z\in\mathcal C/2\mathcal C\}.
\]
Indeed any such exact isometry must be \(X(I+2^r Z)\) for some \(Z\in\mathcal C\), and the norm equation modulo \(2^{r+1}\) reads \(E+Z+Z^*=0\bmod2\). Conversely solving that equation first moves the norm into \(I+2^{r+1}\mathcal C\), where the polar series gives the exact correction without changing reduction at \(r\). Replacing \(X\) by another exact ordinary lift changes \(\bar E\) by a symmetrization, so the test is independent of the choice of \(X\). In particular this is a finite obstruction in the fixed space of \(*\) on \(\mathcal C/2\mathcal C\), modulo its symmetrizations.

At \(r=1\) the analogous exact test is whether some \(Z\in\mathcal C/4\mathcal C\) satisfies
\[
   E+Z+Z^*+2(Z^*Z+Z^*E+EZ)=0\bmod4 .
\]
This is just \((I+2Z)^*Q(I+2Z)\equiv I\bmod8\), necessary for an exact lift and sufficient by the same polar correction. Centralizer saturation in the full matrix lattice ensures that division by \(2^r\) and reduction of its elements use the indicated integral centralizer, not an arbitrary modular centralizer.

For sharpness in the one-extra-digit range, consider the rank-two symplectic module with actions \(\operatorname{diag}(3,1)\) and \(I+8E_{12}\). Here \(d=3\), the integral centralizer is scalar, and \(\operatorname{diag}(3,3^{-1})\) is an isometry and finite intertwiner modulo \(2^6\). Its reduction modulo \(8\) is \(3I\), which no integral isometry realizes; the ordinary lift \(X=3I\) gives \(E=I\) and zero symmetrization on the scalar centralizer. This is the one-digit phenomenon of the cited Tate example. For the two-digit assertion at \(r=1\), use the same action on both lattices, generated now by \(I+E_{12}\) and \(I+E_{21}\), with forms \(J\) and \(5J\). The linear commutator equations have \(d=0\) and scalar centralizer. The identity is an isometry modulo \(4\), but a scalar integral isometry would require \(5a^2=1\), impossible modulo \(8\). The same example is sharp for the one extra digit at \(r=2\).

## 3. Exact horizon near identity from the Lie lattice

For a self-comparison, take a congruence condition \(U\equiv I\bmod p^k\), where \(k\ge1\) at odd \(p\) and \(k\ge2\) at two. Let \(d_{\rm Lie}\) be the largest nonzero Smith exponent of the same commutator equations restricted to \(\mathfrak{sp}(V)=\{L:L^*=-L\}\), with zero convention as above. For any \(r>k\), the exact worst lifting horizon among those finite isometries is
\[
                                  r+d_{\rm Lie}.
\]
The power-series log and exp identify the principal congruence subgroup with \(p^k\mathfrak{sp}(V)\), and preserve congruences at all levels \(S\ge k\). Indeed if two arguments differ modulo \(p^S\), each degree-\(j\ge2\) difference has an extra \((j-1)k\) in valuation; the possible loss \(v_p(j)\) or \(v_p(j!)\) leaves at least one extra digit under the stated thresholds. These identities also apply to finite isometries: lift a matrix arbitrarily near \(I\), then \(\log U\) satisfies the Lie pairing equation modulo \(p^S\), since \(\log(U^*)=\log(U)^*\) and \(\log(U^{-1})=-\log(U)\). That linear equation lifts entrywise because \(JL\) must be symmetric for the alternating form matrix \(J\), including at two. Log is equivariant under conjugation, including by a similitude, so commuting modulo \(p^S\) is exactly the linear Lie condition there. Smith lifting and then exponentiating give sufficiency. For \(d_{\rm Lie}>0\), exponentiate \(p^{r-1}\) times a primitive constrained Smith coordinate of maximal thickness; at \(S=r+d_{\rm Lie}-1\) it is a finite isometry with no integral lift of its reduction at \(r\). This proves sharpness within the congruence subgroup.

The odd-prime global bound is sharp already for the rank-two action of \(I+p^dE_{12}\). For \(r\ge2\), \(\operatorname{diag}(u,u^{-1})\) with \(u=1+p^{r-1}\) is an isometry and finite intertwiner modulo \(p^{r+d-1}\), since \(v_p(u-u^{-1})=r-1\). Any integral isometric centralizer has equal diagonal entries \(\pm1\), so this reduction cannot lift. The Smith thickness here is \(d\) for both the full and Lie intertwiner equations. The contemporaneous [toric monodromy isometry](fermat_higher_rank_toric_tate_recovery_horizon_20261210.md) also uses an inverse square-root correction in its marked period model; here the adjoint is on a perfect pairing and the additional ingredients are the general commutator Smith loss, the dyadic obstruction class, and the exact restricted Lie horizon.

The separation between a linear precision loss and a residual unit-class test is analogous to the [weighted wedge Smith calculation](hardy_weighted_product_hankel_blocks_20261210.md), whereas [fixed-depth Tate type recovery](fermat_tate_fixed_depth_orbit_census_and_gauge_horizon_20261210.md) concerns classifying the objects, not which reductions of comparison maps can lift.
