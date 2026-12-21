# Exact isomorphism and stopping inventory for the Frobenius-slot towers

Use [Nemenyi's ordinary-rung theorem](https://github.com/eliottcassidy2000/math/blob/14b5650b7236c887849e9fca1d280f3ff3056ad1/research/nemenyi-248-contact-third-rung-is-complete.md#a-partially-filled-scalar-slot-gives-arbitrarily-long-exact-towers). Fix d≥r≥2 and write r=Hu with H=2^a and u odd. The theorem sends a nonzero Frobenius-stable scalar slot K⊆F_(2^r) to (σ−I)⁻¹K, where σ is Frobenius. **For fixed d,r, all distinct allowed K give nonisomorphic groups.** The dimension vector below gives the complete inventory, including exact towers with identical order profiles and distinct complete endpoints.

## The group itself remembers the slot

Use the notation U,D,W,Z,A,E_K,Q_K of the rung theorem. An isomorphism of G(K) and G(K′) takes the characteristic square shore A to A and intertwines the faithful images Q_K and Q_K′ on that binary space. This is true whether the isomorphism initially preserves either choice of complement or not: the action of the quotient by A on A is intrinsic.

The characteristic 2-core argument from the rung proof recovers E_K and W=[E_K,A]; the subgroup trivial on A/W has fixed space Z inside W. The two induced actions on the top U and on the tensor coefficient D give maps L and M. As in the cited proof, L normalizes the same ΓL₁ action on both groups, and M is in GL(D); compose with an element of the target complement to arrange L=M=I. This adjustment preserves K′ because K′ is Frobenius stable. Tensor intertwining then forces the map on W/Z to be the identity. The quotient action on Q_K/E_K is now the identity, since its actions on D and U are jointly faithful. Restricted to W, E_K′ acts trivially, so the map on W commutes with the two complement actions. Its possible off-diagonal tensor-to-Z block is zero by the nontrivial natural GL(D) action, and on Z the centralizer of ΓL₁ is the binary scalars, giving the identity. Only a shear U→W remains. It commutes with every base shear, so E_K=E_K′ literally in the standard coordinates, giving K=K′. Conversely equal slots give the same presentation. This compares groups, not just marked realizations.

## Primary-layer inventory

By a normal basis the binary space with Frobenius is the cyclic F₂[X]-module F₂[X]/(X^r−1). Write X^u−1=(X+1) ∏f_i with distinct irreducibles f_i, and put d_i=deg f_i. Each primary summand is cyclic of length H over its factor, so there is exactly one submodule of each permitted length. Consequently an allowed K has a signature (h,e_1,…,e_m) with each entry in {0,…,H}, excluding the all-zero vector. Its binary dimension is h+Σ d_i e_i. The operator σ−I is a unit on every f_i component and preserves its submodule, while on the (X+1) component it takes preimages by adding exactly one layer until saturation. Thus the successive signatures replace h by min(H,h+j), with the e_i unchanged.

In particular first completeness is at rung H−h. Rungs before it double the order and the increment is visible on the natural inner map of the cited theorem. The number of seeds with length t and starting slot dimension s is

    [z^(s−H+t)] ∏_i (1+z^d_i+...+z^(H d_i)),

for 0≤t≤H, excluding the empty slot. The endpoint slots are obtained by h=H, so there are (H+1)^m distinct complete groups in this fixed-(d,r) family. A seed with h=0 and a nonzero other component realizes length H, one step longer than the F₂ start (when u>1).

For instance r=7H: X^7−1 has two distinct cubic factors besides X+1. Choose length one in either cubic component and zero in the other, with h=0. For any fixed d≥7H these give two nonisomorphic towers of length H with literally equal group orders at every rung, **including their different complete endpoints**. This does not encode an infinite loop or a halting test.

## Archive comparison

- [The cube/slab tournament bridge](https://github.com/eliottcassidy2000/math/blob/c9d2dc92be2e39ac1fbd038b67a0c29726d713e6/research/cauchy-cube-octahedral-slab-three-to-five-tournament-tower.md) lets ordinary Aut mix named directions; the characteristic field-slot test above instead proves exactly when labels cannot be exchanged.
- [The two-track fixed-probe clock](https://github.com/eliottcassidy2000/math/blob/dfd11909b5c8e68a54c731175cea7212a13f0c89/research/cauchy-reflected-two-track-fixed-probe-observability.md) also separates unit root components from repeated-root thickening. Here only the primary factor X+1 produces another rung.
- [The 27/125 Moore comparison](https://github.com/eliottcassidy2000/math/blob/294cae2b892fbeb03a79d74e39b8284e7dfc0cf2/research/cauchy-moore-27-125-fermat-pollock-cube-comparison.md) gives an independent reason to track actual primary components rather than global order. The present isomorphism inventory uses the square shores of the finite groups, not any hypothesis about a Moore graph.
