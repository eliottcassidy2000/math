# Exact positive-tape ambiguity after contracting the overlap forest

Take the [arbitrary-overlap residue forest](https://github.com/eliottcassidy2000/math/blob/716c1cf3250109e60c99851340266c3477066f5e/research/shannon-gilbreath-many-overlap-residue-forest-exact-horizon.md), and suppose one feasible integer gap tape g is available. All competing tapes satisfy lower bounds l_j and optional upper bounds u_j, and have the same overlap observations. If ordered endpoint residues prescribe that gap differences are multiples of q, retain that requirement; otherwise let q=1.

Let C_j be the prefix component at position j, and set the potential x on the component of position 0 to zero. Every ambiguity takes the form
```
g'_j = g_j + q(x_(C_(j+1)) − x_(C_j)).
```
For each finite u_j put an arc from C_j to C_(j+1) of weight floor((u_j−g_j)/q), and for each finite l_j put the reverse arc with weight floor((g_j−l_j)/q). All weights are nonnegative since g is feasible. They impose exactly x_v−x_u≤w(u,v), not just necessary bounds.

Write dist for directed shortest-path distance, with infinity when no path exists. The exact range of the change to gap j, divided by q, is **every integer** in
```
[-dist(C_(j+1), C_j), dist(C_j, C_(j+1))].
```
The same holds for the change in any interval sum, by using the two prefix components at its ends. The path inequalities give necessity. For sufficiency at a nonnegative value m between zero and dist(a,b), set x_v=min(m,dist(a,v)), where min with infinity means m, then subtract the value on the anchored component. This satisfies every arc inequality since the clipped distance does. It gives x_b−x_a=m exactly. For negative changes interchange a and b. This works in the unbounded case as well and supplies an actual tape for each admissible value.

Consequently **the tape is unique iff the zero-weight directed graph is strongly connected** on the prefix components. If it is, all x coincide. If not, raise a **source** SCC of the zero-weight condensation to potential one and give the others zero, then anchor. Any arc entering the raised set from outside has weight at least one; outgoing arcs only decrease the difference they bound. This produces a different tape: constant gap differences would force all successive potential differences zero. Thus positivity and bounds can eliminate the entire linear ambiguity at specific tapes, even before the overlap rank stabilizes.

Example: with length-two overlaps on tape (1,1,1), the linear ambiguity is (t,−t,t). At lower bound one, the two directed component arcs are both tight, so the tape is unique. On (2,2,2) the same overlap graph permits t=−1,0,1. This is an exact comparison on feasible integer tapes, not a prime realization result.

Archive guides: [boundary palette compression](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/boundary_palette_compression_20261011.md) suggests distinguishing the abstract interface from feasible lifts; [Hamiltonian precedence gluing](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/recovered_bridges_hamiltonian_precedence_20261208.md) suggests retaining directed inequalities rather than only an undirected component count; [colored Ferrers stripes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ferrers_zeckendorf_stripe_lanes_20261203/README.md) suggest preserving the marked adjacency structure when comparing equally sized integer families.
