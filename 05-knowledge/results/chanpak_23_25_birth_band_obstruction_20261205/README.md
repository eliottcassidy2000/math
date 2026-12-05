# A three-move birth atlas: sharp detours at 25 and 35

These results concern the [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), but do not establish new all-height coverage. The older [23-path seed neighbourhood](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/h23_three_tournament_moves_20261130/NEIGHBORS.md), [canonical target-capped growth](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_minimal_core_grammar_20261122/README.md), and [all-order vertex increment theorem](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4876-deletion-and-flip-increments-of-the-hamiltonian-path-count-an-increment-of-two-forces-at-most-three-paths-the-increment-ladder-thm-013-for-all-orders-and-what-extension-spectra-forbid-for-chan-pak.md) establish the prior interfaces.

## Three kinds of attainability

Unrestricted reachability of an existing tournament is trivial: delete down to a singleton and then build the target as successive induced extensions. Such deletion/extension is monotone in H in the appropriate direction, by inserting a vertex into every path in the smaller board. Thus the maximum height never exceeds the larger endpoint, but the route can fall all the way to 1. This does not prove that a target board exists. A sharper dynamical problem imposes a floor, cap, and optional vertex budget. Minimal order is a target property, not necessarily a ceiling throughout the route.

## First births and arc roles

The minimum-order census begins as follows (H : least order, number of classes):
23:(6,4), 25:(6,2), 27:(6,2), 29:(6,4), 31:(6,2), 33:(6,5),
35:(7,2), 37:(6,5), 39:(7,2), 41:(6,1), 43:(6,2), 45:(6,2), 47:(7,2).
In particular a monotone height itinerary does not imply monotonicity of minimum order.

Write outgoing masks in numeric vertex order, bit j meaning an arc to j. The old 23 seed \(S=(14,60,56,48,33,1)\) moves to \(V=(14,60,56,16,33,9)\) at 25 by flipping pair 3,5. An arc can be tagged by its automorphism orbit, whether it crosses strong components, its lost/gained spanning orders, its signed cycle-packing contribution, and the minimum-order status of its recipient. These notions are useful and not interchangeable. On S, the 3→5 flip loses 7 and gains 9; it gains one directed pentagon and changes no triangle or disjoint triangle pair. In contrast 0→3 is neutral with 3 lost and 3 gained, while 1→2 is neutral with 11 lost and 11 gained. Neutral on H does not mean inert in the path state. On six vertices \(H=1+2(c_3+c_5)+4d_{33}\) by [Grinberg–Stanley](https://arxiv.org/abs/2307.05569).

## A band obstruction at every order

**Claim.** Starting at any minimum-order 23- or 25-path board, any route whose counts stay in [23,35] always has one nontrivial SCC of order six and all others singleton. Therefore it cannot reach 35. This uses no vertex cap.

For the inductive step, a flip wholly inside the six-core either retains a strong six-core or splits it. A reducible six-tournament has H≤15 by ordered multiplication and the exhaustive sizes at most five, so the latter is forbidden in this band. Deleting from the core has H≤15 as well. If a vertex addition or a flip outside the core keeps its original six vertices as one SCC, a second nontrivial SCC would multiply by at least 3, also forbidden. If the unchanged six-core enlarges by exactly one vertex, the larger strong component is a one-vertex extension of that six-core. The least strict extension totals for six-vertex parents at H=23,25,27,29,31,33 are respectively 37,43,45,49,53,57, by exhaustive comparison rows. If the component enlarges by at least two vertices, [Busch's strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) gives H≥45. These cases exhaust the moves.

**Sharp local detours.** From either smallest 25-path class, no route can reach 27 with all heights in [25,29]: by the claim the 25 plateaus only change or pad six-cores, and neither six-core has a flip to 27 or 29. Nevertheless from V we have (stable vertex labels)
- \(25\to23\to27\), flipping 02 then 03;
- \(25\to31\to29\to27\), flipping 24, 35, then 04.

Thus if the cap is the target 27 one must dip to at most 23, and 23 suffices; if the floor is 25 one must rise to at least 31, and 31 suffices. In particular no nondecreasing +2 ladder starting at a smallest 23 or 25 visits every intermediate height: its plateau at 25 cannot change the core order. This is stronger than the finite observation that a particular 25 board is stuck. There is a strong seven-site 25 board (8,1,3,38,15,87,31) that flips to 27 across either 23 or 34; keeping only smallest representatives would also lose genuinely useful arcs.

At 35 the all-order cap bound under floor 23 is sharp: from a relabeling of S, \((8,9,3,52,7,23)\), add a vertex with win mask 31 to get 37. The canonical rows at 37 are \((8,9,3,52,7,87,31)\); flip 13 to obtain a 27 board. Relabel that board to \((16,1,3,7,46,79,31)\) and flip 03 to reach 35.

## Finite route experiment

Over all classes on at most eight vertices, from S with floor 23, every odd target from 23 through 609 is reachable. Its minimum cap is the target itself except at 35, whose minimum cap is 37. This is a separate route to each target, not one nondecreasing trajectory. The next odd count 611 has no representative through order eight. The populations by order 1..8 are 1,1,2,4,12,56,456,6880. Recursively adjoin every comparison row, canonicalize via ordered out-count partition refinement and complete individualization when refinement stalls, and use endpoint-subset DP for H. Search the resulting quotient graph with edge relaxation raising the cap to max(old cap, next H) and reject below the floor. Isomorphism quotienting is exact for these moves because every move transports under relabeling.
