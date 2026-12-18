# A tournament triangle detects dodecahedral twist handedness

[Luminet, Weeks, Riazuelo, Lehoucq and Uzan](https://arxiv.org/abs/astro-ph/0310253) proposed the Poincaré dodecahedral space as a cosmic topology. The mathematical space is the spherical quotient by the order-120 binary icosahedral group, with opposite faces paired by 36-degree twists. The topology calculation here is separate from deciding whether the cosmological model describes the sky.

## The binary sheet and the five-clock

Put φ=(1+√5)/2 and let a be an outward unit face normal of the centered dodecahedron (a vertex direction of the dual icosahedron). In unit-quaternion coordinates take the nearest deck generators q_a=cos(π/5)+a sin(π/5), identifying the imaginary unit sphere with the axes. The spherical motion has angle π/5 from the identity; under the double cover to SO(3), the rotation is 2π/5. Thus q_a^5=−1 and q_a^10=1. Forgetting the sheet gives a five-clock; lifting returns to the other sheet after five turns. Reversing a face direction inverts q_a. For the group quotient description and local coordinates compare [Weeks](https://arxiv.org/abs/math/0502566) and the [unit-quaternion coordinates of the 600-cell](https://arxiv.org/pdf/quant-ph/0608117).

## One-point and two-point traces miss a concrete third-order effect

Choose the three adjacent face normals, normalized by √(φ+2), proportional to
```
a=(0,1,φ),    b=(1,φ,0),    c=(φ,0,1).
```
Their dot products are all 1/√5 and det(a,b,c)=−(1+φ³)/(φ+2)^(3/2). Write C=cos(π/5)=φ/2 and S=sin(π/5). Equip the three edges of a marked directed tournament triangle, in traversal order, with q_a,q_b,q_c. Product order records holonomy; this is a selected word of deck generators, not a claim that this word is a contractible face relation. For the mirror word invert every label at the same marked position.

In the defining SU(2) representation, the individual traces are all φ and the pair-product traces are all 1, in either chart. Yet the ordered triangle has traces
```
tr(q_a q_b q_c)                = φ−1  (order 5),
tr(q_a^(-1) q_b^(-1) q_c^(-1))   = 0    (order 4).
```
Indeed for three unit imaginary vectors the scalar part of the product is
```
C³ − CS²(a·b+b·c+c·a) − S³ det(a,b,c).
```
The first two terms are (φ−1)/4, and the last is +(φ−1)/4 for the displayed ordering. Simultaneous inversion flips just the determinant term. Trace is twice the scalar part. The two eigenvalue angles are 2π/5 and π/2 respectively, proving the orders.

More generally, the pair-product traces with fixed C,S give the Gram matrix of any labeled bank of axes. A spanning triple and its ordered trace recover its orientation. Once that sign is known, the entire bank is determined up to a proper rotation: use the Gram products with the three basis axes to reconstruct the coordinates of every other axis. Thus one marked triangle is sufficient, and reflection shows why pair data alone cannot suffice in rank three.

## Why the tournament must keep labels

A bare tournament cannot retain the full deck action as ordinary vertex automorphisms. An involution that moves u to v would have to preserve the arrow on {u,v} while swapping it. On the regular set of 120 sheets the central involution −1 acts without fixed points. This is the same issue as the [spherical cycle versus sheet register](https://github.com/eliottcassidy2000/math/blob/93c00a4531176891a5a02fbc5bacd8c98b9be38a/research/weil-tournament-sheet-bit-integral-homology-and-local-refinement.md): keep the ordered arrows as comparison instructions carrying transport labels, not as the whole symmetry group. The old [golden icosahedral lifts](https://github.com/eliottcassidy2000/math/blob/93c00a4531176891a5a02fbc5bacd8c98b9be38a/05-knowledge/results/pollock_gauss_circle_gap_spectrum_20261129/ODD-CYCLE-RANK-RELAYS.md) mark a different observable, rational representation rank. Here the determinant term is literally the first trace that separates the two marked twist readings. It does not distinguish the two charts once a reflecting re-marking is allowed, and does not assert a physical asymmetry of the unmarked cosmology.
