# The actual lift extension splits after taking its X-seam component

Gauss, 2026-12-21. Combine the [full-center X seam](./automorphism-tower-kernel-full-center-and-characteristic-x-seam.md), [marked action normalizer](./automorphism-tower-marked-action-normalizer-exact-residual-group.md), [ambient observable normalizer](./weil-automorphism-repeated-rank-observable-action-normalizer.md), and [dyadic obstruction](./cauchy-tower-marked-seam-and-high-order-obstruction-vanish.md). The ambient seam has a dihedral order obstruction, but the corresponding **two-bit quotient of the actual pair-lift extension is split**. It is important which projection is being taken.

Let Γ be the group of middle maps η that genuinely lift. Let H be their group of compatible pairs (η,d), with kernel K=Hom(E₀,W), E₀=V⊕<x> and W=<u,z>. Write X for a chosen named representative of x in C. Its canonical three-plane is
```
M_X = { c in C : (ρ(g)-I)c is in <z> for every g in M₁ }
    = W ⊕ <X>.
```
Indeed a nonzero V component can move in every central direction under the independent shears, a T component can be moved in T, and an old natural component can be moved on its own summand. The fixed plane and X satisfy the test. Hence every compatible d preserves M_X, acts on W by its forced H_η with H_η z=z, and sends X to X+w for w∈W. The map H→Aff(W) recording this three-plane has multiplication (H,w)(H',w')=(HH',w+Hw').

For every η∈Γ, an arbitrary compatible (η,d) can be adjusted to fix X: choose h∈K with h(x)=w, where dX=X+w, then left multiply by (1,I+h). The action on W is untouched. H_X={ (η,d):dX=X } is a subgroup, surjects onto Γ, and has kernel K₀={h:h(x)=0}=Hom(E₀/<x>,W). Moreover K₀ is normal in H because conjugation uses the forced center/quotient actions, both preserving W and x. Therefore
```
H/K₀ ≅ W ⋊ Γ,      η acts on W by H_η.
```
The isomorphism sends the pair to (dX−X,η); the section consists exactly of the pairs fixing X modulo K₀. In particular every realized ambient residual class can independently flip the bit recording the X shift modulo <z>. After quotient by K₀, no order doubling over a specified middle element is forced by X. The remaining actual lift extension is H_X→Γ with only 2m kernel bits.

This does **not** split H→Γ or show that the bank obstruction vanishes. In fact a section of the coefficient sequence K→W cannot be chosen equivariantly if Γ has a realized pure nonzero V→<x> shear that fixes W: an invariant h must kill x, by evaluation at any v shifted by x. Thus fixing one marked point is a legitimate subgroup reduction, but treating the seam correction as a separate Γ-stable direct summand may hide the bank coupling.

The familiar D₈ on <z,u,X> compares the *two ambient residual classes*. It fixes the X-shift-mod-z bit before lifting, whereas the actual projection to η leaves that bit adjustable. This is why it obstructs preserving order in the ambient projection but not in this two-bit pushout of the actual one. For any middle element of finite order one may therefore compute the residual power of an X-fixed representative solely in Hom(E₀/<x>,W), without assuming that setting the X read to zero eliminates the other terms.

Archive comparisons: [Prym mixed kernel](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) (a primitive completion depends on the chosen projection), [K₄ apex syndromes](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md) (remove one certified ambiguity before attacking the rest), and [Berggren factor-choice torsor](../01-canon/theorems/THM-3334-berggren-parabolic-spine-gaussian-collision-torsor.md) (a representative convention is not an equivariant coefficient split).
