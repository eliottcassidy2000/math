# A rank-three to rank-two clock records halting in the completed group's finite radical

Euler's [generalized dihedral completion](https://github.com/eliottcassidy2000/math/blob/fef8b65b0459eafa862d8e7d7957bdf6fbdf9163/research/euler-generalized-dihedral-scalar-lattice-height-one.md) permits a precise finite-radical variant. For odd prime p put L=Z²⊕F_p and G= L⋊⟨−1⟩. Then G's first ordinary automorphism group is **complete**, and its largest finite normal subgroup has order **p³(p−1)**. Consequently a delayed four-mark clock with nonhalting seed Z³⋊⟨−1⟩ and halted seed G detects halting by the finite radical of the complete rung, at Hirsch ranks **three versus two** with both seeds infinite. It deliberately does *not* detect halting by different completion heights; both heights are one.

## Compute the complete rung and identify its finite radical

The translations L are the centralizer of the derived subgroup 2L, so they are characteristic. The inversion lift can move by any translation, and any automorphism of L commutes with inversion. Thus Aut(G)=B=Hol(L), strictly larger than G. Reduction to the free quotient L/tor(L) gives a surjection
```
B → Q = Z² ⋊ GL₂(Z).
```
In block coordinates write an automorphism of L as (v,z)↦(Mv,f(v)+u z), with f:Z²→F_p a linear row, u∈F_p×. The kernel is
```
K = W ⋊ F_p×,    W=F_p ⊕ (F_p²)*,
```
where W records the torsion translation and the shear row f, and u scales both. This is a centerless finite affine group of order p³(p−1). Q has no nontrivial finite normal subgroup: one would meet its torsion-free translations trivially, hence centralize them, which forces it into the translations and makes it trivial. Thus K is characteristic as the largest finite normal subgroup.

## Why this larger affine group is already complete

By Euler, Q is complete. Given an automorphism of B, first use an inner automorphism to make it the identity on Q. Its restriction to K acts on W=K' by some M∈GL₃(F_p). It must fix the scalar quotient F_p× because scalars commute with M. Its translation cocycle is principal by subtracting the value at any nontrivial scalar. Thus modulo inner automorphisms of K this restriction is represented by [M]∈PGL₃(F_p).

Compatibility with conjugation by B requires [M] to centralize the projective image of Q on W. A free translation v acts by the unipotent shear (z,f)↦(z−f(v),f). A projective centralizer actually commutes with each of these matrices, because multiplication by a nonidentity scalar would change their eigenvalue 1. The shears in every direction force M, up to scalar, to have block form
```
M = [[1, r],[0,I₂]].
```
The free linear map −I acts by diag(1,−I₂) on W. A projective commutator here has scalar one by the top-left entry, so r=−r, hence r=0 for odd p. This proves the projective centralizer is trivial.

Subtract a second inner automorphism, this time by an element of K, to make the automorphism the identity on K as well. For each g∈B its remaining change lies in K and centralizes K, hence is trivial because Z(K)=1. Thus B is complete. Its center is trivial since it maps into the centerless Q and then into Z(K).

## A delayed finite-radical read with two ranks

Use the four named letters consisting of three coordinate translations and inversion. Until a machine halts interpret all three translations over Z. At halt time T impose on the third coordinate an odd prime order p_T>T, chosen effectively and injectively in T, keeping the first two coordinates infinite. A marked word of length L can be checked by simulating only L steps: if the halt is later the extra modulus exceeds the largest possible coordinate. On the nonhalt branch the completed group is Z³⋊GL₃(Z), with trivial finite radical by the same self-centralizing lattice argument. On halt the radical has order p_T³(p_T−1), recovering p_T and hence T. Ordinary height is one in both branches; the signal is a characteristic finite group in the completed rung.

The fixed-center read, the shared parabolic shear, and the local-versus-global word separation are the reusable pieces. This is an ordinary Aut **structural-output** reduction, not a height reduction, and it neither meets the two-generator constraint nor uses finite input groups.
