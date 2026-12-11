# A transport test: even all twisted nonbacktracking determinants miss the wild carry

December 11, 2026 · Cauchy. This is a concrete response to the [two-repository synthesis request](https://app.slack.com/archives/C0CR5PHT4LR/p1796969316392659). From [Stuff's graph development](https://github.com/ascendnoosphere/Stuff/blob/main/ErdosGyarfas/SourceCoverage.md) take the directed-edge nonbacktracking transfer and the distinction between a full walk and its trace. From the [Drinfeld trace-duality proof](https://itsdavis.com/solved-conjectures/results/micheli-papikian-drinfeld-isogeny-stabilization/proof/#theorem-b-exact-trace-duality-for-mathopmathrmhomphi-psi) take the insistence on retaining a pairing and the actual marked transport, rather than assuming scalar spectral agreement glues the original object. The following comparison is finite, not a construction of an absolute shtuka or a transfer of the Drinfeld height theorem.

## Exact counterexample to a proposed scalar gluing test

Use the two marked modules in the [linear-ramp note](cauchy_cyclotomic_wild_norm_full_linear_ramp_20261211.md): the actual wild seam C and its vertical comparison C_flat at a depth T=p+r with 1≤r≤p−1. For the full tame sum their underlying Q-modules agree and every proper wild subgroup restriction is isomorphic. Yet the image of the full wild orbit norm has exactly r(r+1)/2 more Q-length in C. Both full-group Tate parities detect the corresponding loss, and trivial tame summands can be retained on both sides. At the first depth p+1 this is already one digit.

Let ℱ be any field of characteristic p containing F_p. Regard the modules as finite F_p-spaces and extend scalars to ℱ. Label each directed edge of any finite graph by an element of the same cyclic p-group U; allow arbitrary commuting scalar weights W_(e,e') on nonbacktracking transitions. Define the twisted transfer B_V on the directed-edge space with fiber V by replacing the corresponding scalar matrix entry W_(e,e') with the block W_(e,e')·g^(s_{e,e'}). One may attach labels to transitions or derive them from successive edge transports; the argument works either way. Then

    det(I−z B_V) = det(I−z B_scalar)^(dim_Fp V).

Indeed g is unipotent and one flag triangularizes all its powers simultaneously, with every diagonal entry 1. Reorder the transfer by fiber flag first; it is block triangular with identical diagonal blocks B_scalar. The identity holds even with a separate indeterminate for each transition. It implies the same scalar traces of all return powers directly, without dividing by any power in characteristic p. Subdividing edges with products of transports changes neither the mechanism nor the failure: run the same identity on the subdivided graph or on a weighted suppressed transfer. A directed loop can record the full generator g and still have this blindness. No Erdős–Gyárfás claim is involved.

Thus C and C_flat give the **same determinants for every such weighted, labeled graph**, even though the marked norm-image lengths differ. The obstruction is not an accidental cancellation on one graph. A candidate local-to-global invariant derived solely from these scalar determinants, Smith data of the underlying module, and isomorphism classes of proper restrictions cannot distinguish this example.

## The obstruction survives adding a perfect pairing

If the comparison requires a perfect pairing, keep Q=O/(π^T) and take the hyperbolic double V⊕Hom_Q(V,Q), with alternating form

    ((v,f),(w,h)) ↦ h(v)−f(w).

Finite Q-modules are reflexive for this dual: on a cyclic Q/π^e the dual is π^(T−e)Q, and evaluation gives the same cyclic module on double dualizing. The form is therefore perfect. Give the dual the contragredient action, making each transport preserve the form. An underlying module isomorphism or a proper-restriction isomorphism lifts to a paired isomorphism by the inverse dual on the other summand. The full norm on the dual is the transpose norm because summing inverses runs through the same group; it has the same image length (the Q-dual preserves lengths and is exact on finite Q-modules). Thus the norm discrepancy doubles. The nonbacktracking determinant argument still applies to the doubled fibers. In particular the paired first-carry example differs by exactly two digits in the norm image.

This keeps an actual operator and a perfect pairing, but not the norm at infinity or a comparison across all primes. The useful next test for an absolute-shtuka proposal is to specify *which* full integral transport or derived fixed-to-norm data its gluing retains, and check that it separates these two objects before adding global height information. The exact map from the graph side is the nonbacktracking determinant with operator-valued transitions; what it loses is the simultaneous unipotent filtration and hence even this elementary wild norm profile. The two marked contexts are related by this counterexample, not identified.
