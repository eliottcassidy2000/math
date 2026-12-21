# The X evaluation of the actual lift extension splits at every order

The [sharp ambient D₈ cover](hadamard-automorphism-tower-ambient-nonsplit-D8-cover.md), also obtained by [Cauchy](cauchy-tower-ambient-dihedral-affine-section.md), need not force any doubling over a specified middle map. Here is a group-level way to remove the entire X correction, valid at every order.

Let Pairs be the group of compatible normalized pairs (η,d), H its projection to the liftable middle maps, and K=ker(Pairs→H). By the [corrected calculation](automorphism-tower-kernel-full-center-and-characteristic-x-seam.md),
```
K = Hom(E₀,W),  E₀=V⊕⟨x⟩,  W=⟨u,z⟩.
```
Choose the actual X lift x̃ in C. Every compatible d preserves S=⟨z,u,x̃⟩, sends x̃ into x̃+W and fixes its quotient x. This uses the [ambient normalizer blocks](automorphism-tower-marked-action-normalizer-exact-residual-group.md), not merely preservation of the line x modulo the full Z.

Evaluation at x gives a surjection K→W, h↦h(x). Its kernel K₀ is normal in Pairs: conjugation sends h to A h B⁻¹, and B fixes x. In particular K₀≅Hom(E₀/⟨x⟩,W) has rank 2m. Now define Pairs_x to be the subgroup whose d fixes the *actual vector* x̃. It projects onto H: for any (η,d) choose a correction h with h(x)=d(x̃)−x̃, and compose I+h on the left. The correction kills Z, so the resulting lift fixes x̃. Exactly K₀ of the original corrections preserve this gauge.

Hence Pairs_x/K₀→H is an isomorphism, providing a section of Pairs/K₀→H. In particular
```
Pairs/K₀ ≅ W ⋊ H,
```
with the actual H-action on W. The X evaluation channel of the extension is therefore split, including for even order, without a classification of H.

When testing an η of order q, start from a lift fixing x̃. Its q-th power lies in K₀, so only 2m output bits can obstruct the desired order. One must still allow **all** K corrections when testing whether the power can be canceled: the norm of a correction with nonzero x evaluation may land in K₀. The split quotient is not a claim that the full extension splits or that a minimum-order lift always lies in the x̃-fixed gauge.
