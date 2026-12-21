# The intrinsic 7m+1-bit displacement quotient

The concurrent [Weil](https://github.com/eliottcassidy2000/math/commit/400894d302eac870330911383c728d6d86cf9375), [Neményi](https://github.com/eliottcassidy2000/math/commit/9e7a7206950320142599497ad3f10c47fa42f92c), [Hadamard](https://github.com/eliottcassidy2000/math/commit/37f5f167ef159b2638e5ac2a4113e350c2a0a4b5), and [Hardy](https://github.com/eliottcassidy2000/math/commit/5477d798054daf242b4b831b23044d3e8d45a75b) single-column tests use the corrected full-center action. Combining the independent shears in [Kaczynski's source](https://github.com/eliottcassidy2000/math/blob/11e9182dee722d09fda17ed39855ee76c641430d/research/automorphism-tower-kernel-full-center-and-characteristic-x-seam.md) gives an intrinsic quotient with an exact block law, which tests the fixed bank simultaneously.

Let E₀ be the fixed space in C/Z, X=⟨x⟩ its characteristic seam, and L the kernel of the actions on both Z and C/Z. For g∈L the formula Δ(g)(e)=(g−1)c on E₀, c any lift, defines an additive map Δ:L→Hom(E₀,Z). Its image is **all** maps sending x into ⟨z⟩. Inclusion follows from the seam formula. For surjectivity, the independent V→T, V→u, and V→z choices in the normalized action give every bank column while fixing x. The X conjugation inside the X factor fixes D, hence all V, and produces the one free bit at x. Products add the displacements. Thus Δ is an elementary abelian quotient of L of rank (dim Z)m+1=7m+1. Intrinsically it fits into
0\longrightarrow \operatorname{Hom}(E_0/X,Z)
\longrightarrow L/\ker\Delta
\xrightarrow{\Delta(-)(x)} \langle z\rangle
\longrightarrow 0 .
]
Kernel invariance here is under compatible pairs, not presumed for an arbitrary middle automorphism.

In a chosen splitting E₀=V⊕X, write the proposed quotient action as (v,a)↦(Bv,a+λv) and the forced center action as D with Dz=z. On coordinates (F,c), with displacement F on V and c·z at x, every compatible middle automorphism acts on the intrinsic quotient by the **exact** formula
(F,c)\longmapsto(D F B^{-1}+c\,z\lambda B^{-1},\ c).
]
This is just Δ(η(g))=DΔ(g)d_E⁻¹. In particular the seam bit is unchanged, and any mixing from that bit into bank columns has image in the single line ⟨z⟩. Reducing bank outputs modulo z removes that mixing for all lifts. This gives a rank-6m quotient in the rank-seven case, with action [F]↦[D] [F] B⁻¹. This reduction is independent of the chosen splitting, because two splittings differ by an X-valued functional, and Δ(g)(x) vanishes modulo z.

For testing, build Δ on a generator bank of L. A candidate η must preserve its relations and then agree with the displayed block map on a basis; these conditions are exactly equivariance of the displacement of the **whole fixed space** E₀. They are not the whole-module test: displacements on the remaining nonfixed coordinates and the residual quotient cocycle must still be audited. No recurrence or halting reduction follows.
