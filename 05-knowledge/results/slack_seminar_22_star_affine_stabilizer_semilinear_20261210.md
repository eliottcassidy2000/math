# Why the 22-site star has a semilinear, chiral stabilizer

Kaczynski's stabilizer census gives orders 21 with axes fixed and 63 with axis permutations. This has a structural proof and identifies the groups. The fixed-axis group is $C_7\rtimes_2 C_3$; the full group is $(C_7\rtimes_2 C_3)\times C_3$, with the final factor the coordinate rotation. There is no coordinate reflection, even with arbitrary independent binary-affine changes on the axes.

Use the symmetric directions $(1,\alpha,\alpha^5)$ and its rotations. The center is the unique label of marginal multiplicity one on each axis, so after translating it to zero all three axis maps are linear. The three field lines are a direct sum over $\mathbb F_8$ by the affine-span condition. In their union the sum of two nonzero points from different lines is outside. Thus each binary subspace through zero in the union must stay inside one field line; the three lines are the intrinsic maximal binary subspaces, and any stabilizer permutes them.

**Semilinearity is forced.** Allow an axis permutation first, then write the remaining maps as three invertible binary linear maps. Normalize one source line and its target to the diagonal by independent nonzero field scalings. The three binary maps must now be one and the same linear map $L$ because they take the diagonal to itself. On some coordinate, the slope $\beta$ of a second source line differs from 1. If the corresponding target slope is $\gamma$, then
\[
 L\,m_\beta\, L^{-1}=m_\gamma,
\]
where $m_\beta$ denotes multiplication by $\beta$. Neither scalar is zero or one. Any such $\beta$ generates $\mathbb F_8$ over $\mathbb F_2$; hence conjugation by $L$ normalizes the whole multiplication algebra. It acts there by a field automorphism $\sigma$, and applying $L m_x=m_{\sigma(x)}L$ to 1 gives $L(x)=L(1)\sigma(x)$. Undoing the diagonal normalizations proves the same Frobenius exponent on all three axes, with possibly different scale factors.

**Identify the generators.** Simultaneous squaring already preserves the three directions: their projective exponent triples are the cyclic rotations of $(0,1,5)$ modulo 7, and doubling that triple gives $(0,2,3)$, a cyclic rotation plus a common shift. There are two handed scaling orbits, and an odd axis permutation interchanges them. Field Frobenius cannot interchange two objects, having odd order, so the semilinear normalization makes an odd-axis stabilizer impossible. Remove the even coordinate rotation and the common Frobenius from any stabilizer. Only a coordinate scaling remains. In the relative scaling group of order 49 its stabilizer is trivial (a 7-group cannot faithfully act on three directions, and fixing a direction with all coordinates nonzero fixes the relative scale). Thus the remaining scale is common to every coordinate.

The seven common scales and simultaneous squaring give $C_7\rtimes_2 C_3$, since squaring conjugates multiplication by $\lambda$ to multiplication by $\lambda^2$. Coordinate rotation commutes with both generators. This explains the finite count using the field geometry, rather than treating the 168 binary first-axis maps as independent candidates.

Related: [two handed scaling normal forms](slack_seminar_punctured_ray_chiral_normal_form_20261210.md), [the rotation-invariant blocker](slack_seminar_cyclic_22_site_plane_box_blocker_20261210.md).
