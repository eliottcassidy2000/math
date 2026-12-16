# A bottleneck bound for modular Witt tap sharing

The [principal-minor law](https://github.com/eliottcassidy2000/math/blob/d16fb2540adf452840a2b03bbc84234bbbeffc71/research/rh-witt-modular-overlap-path-matrix-and-wrap-budget.md) permits a modular graph to replace disjoint singleton cycles by longer mixed cycles. There is nevertheless an obstruction to routing all those paths through a small common vertex set.

Take a phase-marked acyclic baseline, with optional arcs sharing a clock phase. For a tap i, write h_i for its head and l_i for its tail. Let B be a vertex set meeting **every** baseline path from any h_i to any l_j for taps in a specified bank (including i=j). It need not be a separating set for other paths. Then any required nonzero interaction of order r within this bank implies
    |B| ≥ r.
Here nonzero means the desired product of the singleton coefficients remains nonzero modulo the specified prime power, *and* the sum of those factor degrees lies within the truncation horizon.

The proof is independent of field rank. Let P be the path matrix over (Z/p^k)[z]. Factor P=UV by cutting each baseline path at its first vertex of B. The first path factor ends at the named cut vertex, and its interior avoids B. The second starts there with no restriction. Conversely every such pair composes to a path: in an acyclic graph no vertex can repeat in the composition. A length-zero prefix or suffix covers endpoints in B. By Cauchy–Binet, every principal minor of P of size bigger than |B| vanishes as a polynomial over the ring. The extra tap factor z per row does not affect the conclusion. Compare the resulting vanished mixed coefficient against the target product. Thus the obstruction applies at every prime of a CRT read and to nonzero subset products even when every geometric singleton cycle happens to go through the same vertex.

For a bank of invisible Witt taps at modulus p^k, choose the maximum-capacity mark at each tapped position. Write τ_i=min(k,v_p(i)). The exact bound is
    |B| ≥ max {|I| : Σ_(i∈I) i ≤ D and Σ_(i∈I)(k−τ_i) < k}.
No integer-faithful disjointness is assumed. In particular write P=p^k and take the first r taps at multiples P,2P,...,rP. They all have unit capacity, so the bound is at least
    floor((sqrt(1+8D/P)−1)/2).
At every fixed k the necessary width grows at least on the order of sqrt(D). This is the same *interaction-order* obstruction as in the [common phase read bank](https://github.com/eliottcassidy2000/math/blob/3740ec6ca6e1b32cb11f2d38c2c8d40ab4f1e35a/research/rh-witt-global-phase-bank-beats-routing-obstruction.md), but here it bounds an actual shared cut, not interpolation queries.

## Why the two-tap modular overlap is consistent with the cut bound

If the largest surviving interaction is a singleton, one shared rail has a cut of size one. For two taps with a surviving pair, separate rails attain the lower bound two. The overlapping two-tap modular construction achieves size two as well: its center together with one vertex on the private bypass meets every head-to-tail path. No general construction meeting the cut lower bound is asserted. The two-tap overlapping modular example evades the bound only because the mixed cycle uses a bypass avoiding the common singleton vertex. That bypass provides the second path-matrix direction, exactly as Cauchy–Binet requires.

This lower bound is about network ports, not the number of physical rails or the total number of vertices. It does not constrain a graph that converts factor data into ordinary coefficients before constructing the taps, and it does not supply Le Blanc's tensor height estimate.
