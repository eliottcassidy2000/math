# Recover the center action from one displacement quotient

Continue [Kaczynski's full-center correction and intrinsic X seam](https://github.com/eliottcassidy2000/math/blob/11e9182dee722d09fda17ed39855ee76c641430d/research/automorphism-tower-kernel-full-center-and-characteristic-x-seam.md) at repeated rank. When testing a proposed middle automorphism η, the center map d_Z does not need to be enumerated or solved as an independent variable. **One full-rank displacement fixes it uniquely**, and the same construction automatically checks its required conjugation law.

Use M₁, the exact marked sequence 0→Z→C→E→0, and L₀=kerρ_Z∩kerρ_E as in that note. For e∈E fixed by M₁ define δ_e:L₀→Z by g↦g·c−c for a lift c of e. This is independent of c, and is a homomorphism from L₀ to the additive group Z: g and h act trivially on Z, so δ_e(gh)=δ_e(g)+δ_e(h). In particular Kaczynski's rank computation says it is onto for every e∈E₀ outside {0,x}. There is also the exact naturality
```
δ_e(g h g⁻¹)=ρ_Z(g)δ_e(h)     (g∈M₁, h∈L₀).
```
Indeed g⁻¹ takes a lift of e to another lift of the same e, then g transports the displacement in Z.

## A quotient test on η alone

Let η preserve j₁(C), let d_E be its induced isomorphism on E, and apply the necessary checks η(L₀)=L₀ and d_E(x)=x. Choose one full-rank e in E₀, so e′=d_E e is also full-rank (the fixed subspace is transported by the η-equivariance of d_E). A compatible lift must satisfy
```
d_Z δ_e(h)=δ_(e′)(η(h))       (h∈L₀).
```
Thus it must match the two kernels kerδ_e and η⁻¹(kerδ_(e′)). If they differ, reject η. If they agree, the displayed equation defines a unique invertible d_Z, by the two surjections and the first isomorphism theorem. Moreover d_Z is already an η-intertwiner on Z: apply the displacement naturality to g h g⁻¹ on both sides, then use surjectivity of δ_e to get d_Zρ_Z(g)=ρ_Z(η(g))d_Z on all of Z. In a presentation one can evaluate δ_(e′)∘η at chosen preimages of a basis of Z and check the quotient kernel, rather than ranging over GL(Z).

The rest of Kaczynski's extension test remains necessary. Reject if the recovered d_Z(z)≠z. If desired, the entire L₀ check can now be run before solving the section equation: for each basis e_i of E require d_Z δ_(e_i)=δ_(d_E e_i)∘η on L₀, where these maps are still well defined for e_i not fixed by all of M₁ since h∈L₀. This uses no additional unknowns. The resulting residual cocycle vanishes on L₀ and therefore descends to M₁/L₀ in Hom(E,Z); the section correction can be solved over that smaller marked action. If it succeeds, the same 2m+2 free correction dimensions remain. This does not classify the full set of possible η or close a recurrent compiler.
