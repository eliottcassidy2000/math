# Macroscopic chronology hubs: a chromatic count and a joint Dirichlet law

Start with the [one-hub Beta law and leaf-cube proof](https://github.com/eliottcassidy2000/math/blob/0ac0baefaee8dcfba578b0f4a6c71f8880c5e970/research/chronology_fiber_hubs_geometric_and_beta_size_bias.md) and the [marked pair-order gluing](https://github.com/eliottcassidy2000/math/blob/1e7b64f8353237e0429f47bdb3008b5155d2a9a9/research/ramanujan_gilbreath_pair_projection_return_maps_20261213.md). Several macroscopic hubs cannot in general be approximated by independent Beta paths. Keep the exact dependencies on the finitely many marked vertices.

There are n labelled leaves and m labelled hubs; m is fixed. The permission graph on the leaves has bounded degree and e_n/n→λ. All hubs can swap with every leaf except possibly some of the same b named blocker leaves, b fixed; the sets forbidden to different hubs may differ. Hub–hub permissions are arbitrary. A fiber is specified by the directed relative orders of all forbidden pairs and is exactly one adjacent-swap component. The **marker graph** G consists of the m+b marked vertices, includes all forbidden edges involving a hub, and puts a clique on the b blocker leaves to record their observed order. Write a(G) for its acyclic orientation count.

The total number of full fibers satisfies
\[
 \#\mathrm{fibers}\sim \frac{a(G)}{b!}\, n! e^{-\lambda}.
\]
If there are no leaf swaps the same formula without \(e^{-\lambda}\) is exact, not just asymptotic. Acyclic orientations are counted by [Stanley's chromatic reciprocity](https://doi.org/10.1016/0012-365X(73)90108-8), \(a(G)=(-1)^{m+b}\chi_G(-1)\). For common blockers of all hubs, if C is the dependency graph on the hubs, the exact multiplier simplifies to \((-1)^m\chi_C(-(b+1))\). The clique-extension operation here is literally chromatic-polynomial evaluation, not an identification with a prime-driver graph.

## The full marked fiber size

Fix a typical leaf cube with J independent flips and no flip touching a blocker. Its blocker order is fixed. A full fiber above it is an arbitrary acyclic orientation o of G compatible with that order. Let ℓ_i be the numbers of ordinary leaves in the b+1 blocker gaps, and let E(o) denote the linear extensions of the marked orientation. For a marked order π in E(o), set k_i(π) equal to its hub counts in the gaps. Then the exact size above this leaf cube is
\[
 2^J \sum_{\pi\in E(o)}
       \prod_{i=0}^{b}\binom{\ell_i+k_i(\pi)}{k_i(\pi)}.
\]
Indeed a fixed leaf order and a fixed marked order leave only arbitrary shuffles within each gap. Conversely any such shuffle realizes the same forbidden signature. The orientation ensures all the marked orders glue; retaining only pair counts would not suffice in a marker graph with cycles.

Every permutation of the blocker clique allows exactly \(a(G)/b!\) acyclic orientations of G, even if different blockers have different hub neighbors. To see this, proper colorings with a fixed strict order on the blocker colors form exactly \(\chi_G(q)/b!\) for all positive integer q: any bijection between two ordered lists of distinct blocker colors extends to a permutation of the palette. Decompose the polynomial into the strict order polynomials over the permitted orientations and evaluate at −1. By order-polynomial reciprocity each term contributes \((-1)^{m+b}\) since the weak order polynomial at 1 is 1. This gives the constant orientation count. Under a uniform leaf fiber almost every fiber is a cube with its blockers fixed by the [bounded-degree leaf argument](https://github.com/eliottcassidy2000/math/blob/0ac0baefaee8dcfba578b0f4a6c71f8880c5e970/research/chronology_fiber_hubs_geometric_and_beta_size_bias.md). A bad leaf fiber can have at most \(2^{mb+\binom m2}\) full fibers above it (only these forbidden signs can be new). Its contribution remains negligible. For common blockers, \(G=K_b\lor C\) and \(\chi_G(q)=(q)_b\chi_C(q-b)\), giving the stated specialization.

## Two samplings, two joint laws

Let X be the vector of gap proportions and put
\[
 Y(o,X)=\sum_{\pi\in E(o)}\prod_i X_i^{k_i(\pi)}/k_i(\pi)! .
\]
The full fiber size divided by n^m tends to \(2^J Y(o,X)\). The correct joint laws, with independent J, are:
- **Uniform fiber:** o is uniform on the acyclic orientations of G; X is independent Dirichlet(1,…,1); J is Poisson(λ).
- **Uniform order:** draw a uniform permutation π of the marked vertices, orient the forbidden graph by that order, and use X conditional on π distributed as Dirichlet(1+k₀(π),…,1+k_b(π)); J is Poisson(2λ).

For the first law, blocker order is uniform in a typical leaf fiber (the fixed number of marked blocker slots gives asymptotically independent spacings and leaf-swap factorial moments). The equal orientation counts therefore give a uniform o. For the second law, the underlying leaf order remains uniform, and the m named hubs land at asymptotically independent locations conditional on the normalized blocker gaps. Alternatively size-bias the first law by \(2^JY\). Every term of Y integrates to \(b!/(b+m)!\) under Dirichlet(1,…,1), because the factorials cancel. So orientations are weighted by their number of marked linear extensions, those extensions are uniform conditional on the orientation, and each monomial gives the displayed Dirichlet tilt. This also handles b=0 by a degenerate single gap.

For common blockers and mutually movable hubs the allocations under uniform fibers are independent uniform gap choices; under uniform orders the count vector is uniform over weak compositions of m into b+1 parts. For two mutually movable hubs and one blocker, the probability they land in the same gap is **1/2** for uniform fibers and **2/3** for uniform orders. If the two hubs cannot cross each other, it is **2/3 under both**: the different orientation weights, not just the slot geometry, matter. A count of independent paths would miss this distinction.

**Finite replay.** With b=3,m=2 and one unmarked leaf, enumerate all 128 possible hub–blocker/hub–hub dependency patterns. On 92,160 orders, the exact shuffle formula agrees on 24,192 fibers, and the count of orientations compatible with each blocker order is constant in every pattern. The model is an abstract permission graph; it gives neither a distribution nor a legal reordering of actual prime drivers.
