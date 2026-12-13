# A sharp loss margin for cubic paid grafts with twin donors

**Proved for the local move.** At a central edge of a one-page graph, consider Weil's two-link paid graft. A donor pair moved contributes two new spokes; a recipient pair paid costs three edges; the erased central triangle costs three more. There are connected, arbitrarily large cubic contact graphs on which even the full endpoint test gives no positive gain in either direction. In the forward direction every nonempty move loses at least (4/7) times the number of moved donor pairs before the central cost, with equality at arbitrarily large orders. This is not a statement about unrestricted extremizers or either limit of [Erdős #600](https://www.erdosproblems.com/600).

**Start with the atlas.** The [guarded allocation card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) retains actual paid contacts; the [reciprocal permission card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/reciprocal-majority-port-entropy.md) shows why two endpoint constraints must be counted together. Use [Weil's exact two-link matching test](https://github.com/eliottcassidy2000/math/blob/6106a32c832299bf3708eb19d177033bf10524ef/research/erdos600-two-link-paid-graft-hall-expansion.md). Compare the [degree-two both-shore theorem](https://github.com/eliottcassidy2000/math/commit/4bc940cf989e677dad6a0f71942af9b70dc98052) and [one-shore degree-two reduction](https://github.com/eliottcassidy2000/each-problem/commit/57d06cbea64d0a0111cad8d6bc639a3292ff390e). The hypothesis really changes at degree three.

## Construction and capacity

Start with a connected simple cubic bipartite graph H between units and connectors. Replace each unit by two twin donor pairs and three recipient pairs, one for each incident connector. Both twins meet all three recipient pairs; each recipient pair also meets its corresponding connector, now a third kind of donor pair. Realize every pair contact by a double panel (two disjoint edges between the two pairs). The contact graph is connected and cubic on both shores.

In a double panel either both actual edges survive or neither survives. A donor or recipient pair sharing two surviving panels would use each of its two physical endpoints twice. The exact endpoint matching condition is therefore equivalent to a matching on pair nodes, in either direction. If S is moved and D paid, simply count contacts: every moved pair sends at least two contacts into D and every paid pair receives at most three. This proves 2|S|≤3|D|, so no orientation of the graft gives positive pre-central gain. In the reverse direction choose all three recipients from one unit as donors, and pay its two twins. The old connectors are distinct since H is simple, so the three remaining contacts are a matching. The pre-central gain is exactly zero.

## Forward loss and sharpness

Write s and d for the numbers of units with one and two selected twins respectively, and c for the number of selected connector donors. A unit with one selected twin needs two paid recipients. A unit with both selected twins needs all three paid, since each unpaid recipient would otherwise meet both selected twins. Hence |D|≥2s+3d. Also |D|≥2c: each connector needs at least two paid neighbors, and every recipient meets only one connector. Thus
$$
 |S|=s+2d+c\le (2/3)|D|+(1/2)|D|=(7/6)|D|.
$$
Equivalently 3|D|−2|S|≥(4/7)|S|.

To attain equality, take any connected simple cubic graph on an even number h≥4 of selected units. Its edges become the 3h/2 connectors, each attached to the two ends of its edge. Partition those connectors into groups of three and attach each group to one additional unselected unit. The resulting H is connected, simple, cubic and bipartite. Select the twins at the h original units and every connector. Pay all 3h recipient pairs at the original units. Each connector retains its own distinct recipient at an unselected unit; no twin retains any contact. Thus |S|=7h/2 and |D|=3h. The total loss including the compulsory central costs is 2h+3. The smallest control, H=K_(3,3) (also obtained using a two-unit three-edge multigraph as the first stage), has nine pair nodes on each shore. Exhausting 511 nonempty S and 512 D in each direction yields minimum loss ratios 4/7 and 0 respectively; the best pre-central gains are −4 and 0.

## Actual one-page host; what cannot be inferred

Build the central triangle and the prescribed link triangles at its two ends, then insert the indicated double panels and give each individual cross edge a fresh private triangle tip. This realizes the pair data. There are no unintended triangles before adding tips: the only within-shore edges are link pairs, and a double panel is a matching. Each tip has just two neighbors. Thus all old edges have exactly one page. These witnesses need not be extremal, and can admit repairs around other central edges. The example rules out extending the degree-two proof by assuming that connected high-degree pair contacts necessarily admit a positive paid move at that edge, even if one tries both directions. A different repair, or a reason that such panels cannot dominate actual extremizers, is still needed.

### Reproduction of the nine-pair control

Label recipients (u,j) with u,j in {0,1,2}; their three neighbors are twin nodes 2u and 2u+1 and the connector node 6+j. For each S,D test maximum degree one on the surviving contact subgraph from S to the complement of D. Count and optimize 2|S|−3|D|. Swapping shores before repeating gives exactly three nonempty neutral moves. The inequalities and infinite equality construction above do not depend on this enumeration.
