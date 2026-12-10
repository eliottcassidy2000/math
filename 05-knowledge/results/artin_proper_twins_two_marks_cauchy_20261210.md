# Proper-restriction Artin twins: two marks and the canonical overlap clock

December 10, 2026. A finite Artin follow-up to [Fermat's augmentation-kernel twins](https://github.com/eliottcassidy2000/math/commit/de00aa8c3bb6679e6caa658e2b7c065cac6435de). It supplies an explicit separator once the two local invariant subspaces are marked in the same ambient space. This is not a statement about analytic descent or unmarked completion data.

Let G be a noncyclic finite ℓ-group, m the number of maximal subgroups, X the union of their coset spaces and n=|X|=ℓm. Put D=ker(Z_ℓ[X]→Z_ℓ), and use D∨ for its dual. Work first modulo ℓ. For a maximal subgroup H, the orbit H's own coset space splits into ℓ fixed points and every other coset space is transitive under H. Removing one chosen H-fixed point, Fermat's permutation description gives

    dim D^H = dim (D∨)^H = ℓ+m−2

where all fixed spaces in this section are taken after reduction. Any two distinct maximal subgroups generate G, so the intersection of their fixed spaces in the common ambient module is the G-fixed space. Fermat's formulas give dimension m for D and m−1 for D∨. Therefore **two jointly marked maximal-subgroup fixed spaces separate the twins already at depth one**, and one proper-subgroup mark never does. Equivalently, the two fixed spaces span dimensions 2ℓ+m−4 and 2ℓ+m−3. This is an overlap of invariant subspaces, not just their dimensions supplied separately.

## Explicit change of anchor

For a chosen fixed point x on a proper subgroup, compare D with D∨ using the perfect bilinear form B_x(v,w)=Σ_(z≠x) v_z w_z. It is the ordinary permutation pairing in the chart e_z−e_x, z≠x. Two anchors x≠y give maps that agree with their respective local actions but not necessarily with one another. In the x chart, indexed by z≠x, their relative transition T=B_x^−1 B_y is

    T=I+J−E_yy,

where J is the all-ones matrix, and E_yy is the diagonal projector to coordinate y. In fact B_y differs from B_x by v_x w_x−v_y w_y and v_x is minus the sum of the chart coordinates. This fixes the codimension-two subspace on which both the chart sum and the y coordinate vanish. On the span of the all-ones vector 1 and e_y, T sends 1 to n·1−e_y, and e_y to 1. Thus the nontrivial quotient data satisfy t²−nt+1; this is a marked rank-two difference, despite identical unmarked local restrictions. The transition is defined for these canonical chart choices and is not claimed invariant under arbitrary changes of both local comparisons.

For ℓ=2 the transition mod 2 has exactly one length-three Jordan block and all remaining blocks have length one. Indeed A=T−I has rank two (the chart sum and y coordinate are independent); on its image A has rank one since n is even, and A³=0 mod 2. In this case n=2(2^r−1) where r≥2 is the Frattini rank. The exact order of the transition mod 2^k is 2^(k+1) for every k≥1. To see this put c=n−2, so c=0 mod 4. The displayed action on the image gives A³=c(A²+A), and binomial expansion gives

    T⁴−I=n² A+(6+5c+c²) A².

The first coefficient is 0 mod 4 and the second is 2 mod 4, while A² mod 2 is nonzero. Hence T⁴=I+2B with B mod 2=A², nonzero and square-zero. Then T⁸−I has valuation exactly two by squaring once, and every further squaring raises the valuation by exactly one. This proves the order claim, since T mod 2 already has order four. Direct modular iterates checked n=6,14,30 through depth six. It supplies a concrete longer overlap clock, rather than contradicting the invariance of the separate local readouts.
