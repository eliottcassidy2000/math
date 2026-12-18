# One-extra-read cover fibers of paired exchange banks

The [complete swap example](https://github.com/eliottcassidy2000/math/blob/c5179f8b7ed2503c2e436f07617cbc0a638c82ff/research/riemann-singleton-shore-two-edits-sharp-defect.md) gives costs 0,1,2 above 2k. The cost curve alone does not count its witnesses. For a balanced paired exchange bank with a perfect matching and strongly connected contractions on its components, the entire one-extra-read cover fiber is a vertex-deletion order-filter polynomial.

Take named shores X,Y, install both reference shores, and for each bipartite edge x_i y_j install Y−{y_j}+{x_i} and its complement. Choose a perfect matching and relabel its pairs so they are x_i y_i. Contract these pairs, using an arc j→i for each swap x_i y_j. Assume each weak component D_c of this contracted digraph is strongly connected; write n_c for its vertex count. For a digraph D define
```
P_D(z) = Σ_(r∈V(D)) Σ_(U successor-closed in D−r) z^|U|.
```
Successor-closed means an arc leaving U cannot end outside it. Put P_D^rev(z)=z^(|V(D)|−1)P_D(1/z). Then the generating function for the number of distinct covers of cost **exactly** 2k+1 is
```
Σ_(k≥0) (# covers at cost 2k+1) z^k
 = [Σ_c (P_(D_c)(z)+P_(D_c)^rev(z))] / ∏_c (1−z^n_c).
```
At a level where the optimum is 2k+1 this counts its entire optimal fiber. It also counts cost-2k+1 covers at levels that admit a cheaper one. Root multiplicities are literal; the formula counts neither labeled read schedules nor selected witnesses multiple times.

## Why the exceptional pair is a deleted vertex

Suppose X is the heavy shore at total 2k+1, so X weighs k+1 and Y weighs k. Every edge j→i enforces 0≤x_i−y_j≤1. The matching edges and the total difference force x_i=y_i except at a uniquely named pair r, with x_r=y_r+1. In every component not containing r, strong connectivity forces uniform weights: an arc gives y_i≥y_j and directed paths go both ways.

In the component containing r put t=y_r. A simple path from r to i gives y_i≥t, as every target after leaving r is ordinary. A simple return path to r gives y_i≤t+1, since the final exceptional edge allows at most a one-unit downward jump. Hence every ordinary y_i is either t or t+1. On D−r the inequalities are exactly that the upper group U be successor-closed; the one-unit upper inequalities are automatic. Edges out of r permit either ordinary weight, and edges into r also permit either, because x_r=t+1. Conversely these weights satisfy every support. This component contributes n_c t+|U| to the light-shore total. If Y is heavy the same calculation uses the reversed digraph, where successor-closed sets correspond by complement to those of the original D_c−r. Summing over the unique marked component and pair, and the nonnegative uniform base in every component, gives the generating function.

## Examples and a named-poset readout

For one directed cycle, deleting a vertex leaves a chain, so there is exactly one filter at each size for each deleted vertex. Thus there are 2n cost-2k+1 covers at every k. A complete swap graph only allows empty or full filters after deletion, giving n such covers at residues 0 and −1 modulo n, and none elsewhere. For the six-probe cycle and K_(3,3) this exposes the fiber behind the [matching-contraction cost comparison](https://github.com/eliottcassidy2000/math/blob/772c9d9542ed04b5e8561899de0b8d143228c9f2/research/littlewood-balanced-exchange-matching-contraction-one-read-law.md).

Any poset filter polynomial can occur as the **marked** exceptional-pair readout: take a digraph for the poset order, add a hub with arcs both ways to every old vertex, and use the hub as the named exceptional pair. Its deletion exposes exactly the poset. Deleting any other vertex retains the bidirectional hub and an indecomposable component, contributing only the empty and full terms. Thus with the heavy shore marked, the full polynomial recovers the poset filter enumerator after subtracting the other vertices' endpoint terms. With no heavy-shore mark the observation symmetrizes sizes s and n−1−s. A strongly connected tournament gives a different restriction: after vertex deletion its strongly connected components are totally ordered, so each root contributes at most one filter of each size.

The single-component formula matched exhaustive integral multiplicity enumeration on 450 seeded small demand cases. This is a marked entropy calculation for repeatable singleton banks, not a fixed-offset cellular-automaton bound.
