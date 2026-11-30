# Twenty-one marked exits from nine, and why the two sides of 25 cannot join

**PROVED from a bounded exact enumeration.** With the Hamiltonian path $0\to1\to\cdots\to n-1$ fixed, the number of single free-tile flips increasing the ordinary Hamiltonian path count from 9 to 11 is $21(n-4)$ at every $n\ge5$. At seven vertices there are **63** of these edges in the 15-dimensional cube. The 21 is already present on the five-site strong core. The two classes with nine tilings there have different exit distributions.

| Outgoing adjacency masks on five vertices, bit $j$ meaning an arc to $j$ | Viewpoints with no exit to 11 | With one | With two | Cube edges to 11 |
|---|---:|---:|---:|---:|
| $(2,4,17,7,11)$ | 4 | 5 | 0 | 5 |
| $(2,16,3,7,13)$ | 0 | 2 | 7 | 16 |

The count $5+16=21$ counts marked edges across two fibres. In particular the two 9s are distinguished by what one free tile can do. Counting an isomorphism-class edge once or merging converse lines can give a different number. Here the history is an increasing sequence of path-fixed tilings, one physical free arc flipped per step, and the height is the ordinary Hamiltonian path count $H$ of the associated class.

## The size series of any strict unit route

Let $h\ge5$ be odd and let $r_{n,\ell}(h)$ count chronological paths through labelled tilings at heights $h,h+2,\ldots,h+2\ell$ for $\ell\ge1$. Coordinates can be reused. Write $r^{\rm sc}_{m,\ell}$ for the same counts restricted to a strongly connected bottom tournament. Then
$$
 \sum_{n,\ell\ge1}r_{n,\ell}(h)z^n t^\ell
 =\frac{1}{(1-z)^2}
   \sum_{m,\ell\ge1}r^{\rm sc}_{m,\ell}(h)z^m t^\ell .
$$
**The numerator is a polynomial.** For the indicated starting heights it is exactly

| $h$ | Numerator |
|---:|---|
| 9 | $z^5(21t+30t^2+62t^3)$ |
| 23 | $70z^6t$ |
| 25 | $44z^7t$ |
| 55 | $0$ |

**Proof.** The [strong active core theorem for unit edges](../chanpak_arc_fiber_grammar_20261122/README.md) gives one common nonsingleton strong component $C$ at both ends of each edge. All other components are singletons and the flipped arc lies inside $C$. At every intermediate tournament this component is uniquely determined, so consecutive edges use exactly the same $C$. A fixed Hamiltonian ordering places it in a contiguous interval. Erasing the exterior singletons preserves all heights and the entire chronological route, and restoring them has exactly $n-m+1$ choices for a core on $m$ positions. The strong floor of Busch bounds $m$ in terms of $h$. A strictly increasing route within any fixed finite order has bounded length. This establishes the series before enumeration. The same argument works for an unmarked physical sequence with changing viewpoints to bound the strong order. [Busch's strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf)

In particular there are physically realizable edges $23\to25$ and $25\to27$ at every order at least seven. **No physical walk at any order joins them in succession, even allowing any number of count-preserving flips at 25.** The former requires a six-site strong component, the latter a seven-site one. The old [order-six birth obstruction](../chanpak_birth_atlas_metagraph_20261117/metagraph/PROOF.md) gives the local score sequence reason for the missing $25\to27$ edge at the smaller order.

Indeed a count-preserving flip retains the sets of all nonsingleton strongly connected components. If its arc is between components and either component is nonsingleton, or another component lies between them, reversing the arc creates a directed triangle across the cut. No old directed cycle used the arc. The [odd-cycle packing formula](https://arxiv.org/abs/2307.05569) then gives a strict increase. The only neutral cross-component reversal swaps consecutive singletons. A split by a neutral internal reversal would be a forbidden neutral merger in reverse. This proves invariance under arbitrarily many neutral steps. Even adding or stripping exterior singleton padding between steps cannot repair the order mismatch.

## What neutral moves buy

At every *attained* odd starting height from 5 through 73 the exact largest endpoints obtainable by successive gains of two are given below. The second row requires a single fixed viewpoint throughout; allowing arbitrary viewpoint changes gives the identical row. The third row allows any number of neutral flips, again giving the same maximum with or without a fixed viewpoint. The two genuine height holes 7 and 21 have no starting state.

| Bottom | 5 | 9 | 11 | 13 | 15 | 17 | 19 | 23 | 25 | 27 | 29 | 31 | 33 | 35 | 37 | 39 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Strict |5|15|15|15|19|19|19|25|27|33|33|33|35|35|39|39|
| With neutrals |5|15|15|15|19|19|19|25|31|33|33|33|35|35|39|39|

| Bottom | 41 | 43 | 45 | 47 | 49 | 51 | 53 | 55 | 57 | 59 | 61 | 63 | 65 | 67 | 69 | 71 | 73 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Strict |45|45|49|49|51|53|53|55|59|59|63|63|67|71|73|77|77|
| With neutrals |45|45|49|49|51|53|53|55|59|59|63|63|67|77|77|77|77|

Finiteness at **all** orders follows since a strong tournament on nine vertices has at least 75 paths, and the strong minimum increases thereafter. For neutral preparation before the first rise, the preceding component argument gives the same core bound at the first rise. All singleton exteriors can be erased throughout, or added to bring the active core to order eight. In the fixed-path case a neutral swap of two adjacent singleton components would reverse a prescribed path edge and is unavailable. In the isomorphism quotient it is a loop.

On the seven-vertex chart index the 15 free pairs $(i,j)$, $j\ge i+2$, lexicographically from bit zero. A set bit means a backward arc. One shortest preparation at 25 is
$$
 19\to17\to16401\to16403\to16435
 \qquad (H=25,27,27,29,31).
$$
One neutral step at 27 creates the continuation to 31. The separate height-23 route ends at a different type of 25. Similar distinctions at 15 show that the individually possible $9,11,13,15,17,19$ cannot occur on a single such walk. At 55 the nearest one-arc exits downward and upward from any representative, optimizing independently, are **49 and 59**. They can be realized by one representative on seven sites, by flipping bit 2 or bit 5 of mask 81 respectively. To exclude the closer values 51, 53 and 57 at all sizes, observe that each is coprime to 55. The bidirected union of the two completions has one active component and exterior factors one. At least one orientation of this component is strong. For an arc crossing strong components a reversal either joins the entire interval it spans into one strong component or swaps consecutive singletons with no change of height. This yields the bound eight by the larger candidate height 57. It is thus an eight-site exclusion. [General bounded physical-edge decision](../chanpak_profinite_automata_20261122/BOUNDED-DECISION.md)

### Reproduction

The [C++ calculation](GEOMETRY.cpp) enumerates every Hamiltonian order on one representative per ordinary isomorphism class from the repository's [small catalogue](../../../session212/cycle-levels). It records the positional backward mask of each ordering and checks that every mask has exactly one class label. On the resulting cube it scans the $H\to H+2$ edges. Descending-height dynamic programming computes the farthest endpoints. Contracting neutral edges before that calculation permits neutral preparation. The same passes on the class quotient give arbitrary-viewpoint endpoints: every physical nonloop class adjacency has a common viewpoint by the [all-order fixed-path edge theorem](../chanpak_tiling_viewpoint_20261123/LINES.md), and any quotient trajectory can be physically labelled recursively along its successive edges. The path-fixed and quotient maxima in the tables were computed separately. The check for the generating numerators sums the chronological walks emanating from each strong bottom mask. At order seven there are 32,768 masks and 456 classes, at eight there are 2,097,152 masks and 6,880 classes.

From the repository root run

~~~sh
c++ -std=c++17 -O3 05-knowledge/results/seven_path_fifteen_choices_20261130/GEOMETRY.cpp -o /tmp/seven-routes
for n in 3 4 5 6 7 8; do /tmp/seven-routes "$n" < "session212/cycle-levels/classes$n.rows"; done
~~~

This is a bound on increasing physical histories beginning at the indicated heights. It leaves open the different question of which ordinary counts occur individually beyond the verified range.
