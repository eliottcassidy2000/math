# Exact numeric interiors and bounded terminal windows still fail on Darby's ordinal host

2026-12-12. Follow-up to the [actual ordinal lift](https://github.com/eliottcassidy2000/math/blob/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a/research/erdos592-darby-interior-palette-ordinal-lift.md), the [shift-graph dictionary](https://github.com/eliottcassidy2000/math/blob/9b94ec0a9450713ba70b02b39705a2324fbe5cc8/05-knowledge/results/riemann_erdos592_shift_graph_exact_word_budget_20261212.md), and the [five-batch skeleton](https://github.com/eliottcassidy2000/math/blob/1c1ffbbdb8d7cb7e3def22be793989ba0a6178d0/05-knowledge/results/riemann_erdos592_five_box_shortest_shift_seams_20261212.md).

**Claim.** In Darby's Γ₁ graph on G_(ω³), a finite palette fails even if it reads the exact numeric coordinates of the three interior runs of the outer endpoint, including their marks. It may additionally read the first and last m numeric coordinates and marks of *both* endpoints, for any fixed finite m. The window radius can even be an arbitrary finite function of the interior marked-word type. The reader need not be computable. It does not get the total endpoint lengths, the complete exterior runs, or the positions of the observed labels relative to unread coordinates.

## 1. The realization has a free infinite alphabet

The countdown proof uses a fresh label greater than a specified finite bound at each step. A block selector of size h fixes the number of future countdown steps, but those steps need not use small labels: each can have any fresh larger label. Thus the original seven-batch lift or the five-batch lift runs unchanged over **any infinite subset H of the naturals**. Even when padding is large, only finitely many labels are spent in each block, and there is always a new label in H above the current bound.

For terminal windows, in the first batch of each of A, B and C make the first ω-countdown arbitrarily long, by taking its selector greater than m+3. The first m marks are then the same pattern for all three vertices: fixed opening-selector marks followed, if the window is long enough, by ordinary active-countdown marks. Make the last finite countdown of each endpoint long the same way. Its last m positions are ordinary until the terminal box. This does not affect the interior itineraries: finish the initial padding and prepare the required central countdown as in the lift, and add the final padding only in the last batch. Start each vertex in order A,B,C and finish them in the reverse order C,B,A.

For each of AB, AC and BC the observed increasing list therefore has the same role order:
```
outer initial window | inner initial window | outer's three interior runs |
inner terminal window | outer terminal window
```
The outer endpoint here is the first endpoint in the nine-run projection. The orientation of all three edges agrees with the order of the starts. The initial windows are in the first batches and the terminal windows in the last batches, and the five-batch word shows their claimed relation to each of the three interior lists. Windows and interior reads are disjoint in these witnesses. No unread exterior marks enter this list.

## 2. Homogenize only the finite types needed for the obstruction

Suppose there are b palette colors. Use the first N=2^b+1 labels of the order-two shift graph, and just the finite set of types E(s,j) with 0≤s<s+j<N. Choose windows large enough in the lift for the maximum requested radius over this finite set. For each type separately, the observation consists of a fixed number of distinct numeric labels. For the type E(s,j) with radius m the arity is 2j+2s+1+4m. Its positions, roles, and marks are fixed even though the numbers vary. The palette defines a finite coloring of subsets of the naturals of this arity: sort the numbers and insert them into those positions. If the observation is not realizable by an edge, assign an arbitrary color. If it is realizable, its color is well defined precisely because the palette reads only these data.

Apply infinite Ramsey for fixed arity successively to this **finite** list of colorings. The resulting common infinite set H makes every type monochromatic as a function of its numeric labels. One now has a single color per E(s,j) on H. By the shift graph lower bound, two adjacent types (q,p) and (p,r) have the same color. Lift their triangle with numeric labels in H. Its AB edge has the long type, and both other edges the short type, with the prescribed window roles, so all three edges get that color. Contradiction.

No Ramsey claim across all arities on a single set is needed. For b=2, the pentagon uses just five types and five finite-arity colorings. The hard next reader is one whose observation length or placement forces it to see into the selector padding, for example one that includes the exact lengths of the exterior runs. This result does not rule out unrestricted edge-colorings of Γ₁ or settle Erdős #592.

## Relation to adjacent results

This and the exact-total reader obstruction use the same finite Ramsey step but in different places: the exact-total argument registers whole endpoints on a common ray, whereas here the ordinal countdown lets one freely choose an infinite alphabet and the observation has a fixed finite arity once its interior shape is specified. The distinction is not rounded versus exact labels. It is whether the reader can see *where the arbitrarily long ordinal padding went*.
