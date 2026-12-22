# Simultaneous occupancy makes the cubic crossover strictly more expensive; weighted inversion compiler

A continuation of [the one-path lower bound](https://github.com/eliottcassidy2000/math/blob/28156d6b5cc1625cebc5e8e9dfe36f8c6f0e70b6/research/shannon-planar-cubic-crossover-ratio-lower-bound.md), [Riemann's first/last-contact argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797967328700529), and [the parsimonious occupancy switch](https://github.com/eliottcassidy2000/math/blob/ce9f2317c08d57976543da5221e73fd410a720f1/research/kaczynski-planar-cubic-dyadic-crossover-occupancy-switch.md). All graph vertices below refer to actual physical sites, not an abstract quotient. Scope: finite directed positive-weight balance models, not realization of a tournament comparison table.

## Strict lower bound for four-word dyadic crossings

Let a plane subcubic DAG in a disk have four degree-one alternating terminals, a high input/output of weight U=mV (integer m>=2) and low input/output of weight V. A selected arc carries its full weight or zero; conservation holds at every nonterminal. Assume the heavy-only, light-only, and both-on boundary words all admit lifts. Then the graph has at least **4m cubic interior sites**. For dyadic m, the known parsimonious construction has **6m-2 cubic sites**, after suppressing degree-two routes; in particular the ratio-two bracket is 8..10, not a claim of exact optimum.

Proof: choose a path P of the light-only lift. Every weight on P is <=V, since that lift has total mass V and no cycles. Every heavy-only flow path from its designated source to designated sink crosses P, since terminals alternate. The prefix at first contact enters P through the sole off-path incidence at a vertex, as does the last exit; they are distinct types of cubic sites. Each such incidence has current <=V, by conservation and the bound on the two path arcs. Counting first-contact flow and last-contact flow gives at least m entry and m exit sites. The union of first-contact prefixes is a rooted directed acyclic network off P with at least m sinks and one source; counting indegrees/outdegrees needs at least m-1 branching cubic sites. Last-contact suffixes similarly need m-1 merging sites. Prefixes and suffixes lie on opposite shores, independently of any later crossings; all four banks disjoint. This gives the existing bound 4m-2.

Suppose equality. Delete edges never used in any feasible lift and suppress all degree-two series vertices (their two weights must match if used). This leaves the same or fewer cubic sites, so equality persists. Every cubic site belongs to one of the four charged banks. The entry/exit incidences all have weight V and carry V in heavy-only flow: there are exactly m of each. Equality in the branching count means the prefix network is a full binary split tree, with no merge, and the suffix network is a full binary merge tree, with no split. These trees exhaust their cubic incidences, as do the 2m charged sites on P. No additional edge can connect to any of these sites. The high-only input therefore forces the entire split tree in *every* lift with high input on: each internal edge has weight equal to the sum of its two children, by the high-only conservation. In heavy-only flow the sequence of entries and exits along P must alternate, starting with an entry: its initial current is zero, incoming flow increases it by V, outgoing decreases it by V, and every path edge has capacity <=V. In the both-on lift the first entry is impossible. It gets V along P from the low terminal, and V from its forced high-tree branch, but the outgoing path arc has weight at most V. Thus equality cannot occur. Finally the number of cubic vertices is even by the degree sum, since the four terminals have degree one and all other nonisolated vertices now have degree three or two. So at least 4m.

For the upper bound the trimmed occupancy exchanger has six ordinary vertices, two of degree two (its upper straight rail was deleted). Suppress those two; four cubic sites remain, and its four intended boundary states have unique lifts. Rotate m equal high lanes past the low lane in m such exchanges, using a binary splitting and merging tree each with m-1 cubic sites. Conservation of the unequal marked boundary weights and the forced successive exceptional-lane swaps prove the original parsimonious signature. Thus 4m <= cubic complexity <=6m-2.

## Weighted inversions instead of expanded factorial routing

Take n wires with weights 1,2,...,2^(n-1), in that input order. For a permutation pi, let I be its inversion set on original labels i<j. Make a monotone adjacent-transposition layout, swapping each inverted pair just once. Each pair has fixed ratio 2^(j-i), regardless of intermediate position. Substitute the parsimonious two-wire box independently at each swap; section by section the marked bits have unique lifts. The total cubic count is at most
  sum_(i,j in I) [6*2^(j-i)-2].
This is markedly smaller than a quadratic routing of the fully expanded units when the permutation is reversal. For reversal write
  S_n=sum_(d=1)^(n-1) (n-d)2^d = 2^(n+1)-2n-2.
The upper bound becomes 6 S_n - n(n-1). It is O(2^n), not O(4^n).

A lower bound for **any** subcubic DAG realizing reversal uses the simultaneous-heavy word with all n-1 input wires of weight >=2 active and the lowest one inactive. Compare it with lowest-only and choose a lowest-only path P. Every heavy source is on one shore of that path, every heavy output on the other. Although the large flow may permute provenance, all paths from any source to any sink must cross P. Total mass K=2^n-2, and all P weights <=1. Thus K distinct entries and exits are needed. Prefixes have n-1 sources and >=K sinks, hence >=K-(n-1) splits, with the same number of merges for suffixes. Total cubic lower bound 4K-2(n-1). This argument does not require unique lifts, only the stated boundary words. For n>=2 the construction and lower bound prove optimal exponential order, with asymptotic ratio at most 3 in cubic site count. More generally fix any port of weight V and take a set of other wires whose input terminals lie on the same shore and whose output terminals are on the opposite shore (relative to that port); writing W for their sum of weights and k for their number gives lower bound 4 ceil(W/V)-2k by the same argument. This is a subset transport cut, stronger than charging only the largest of the pairwise inversions.

## Replay of the arithmetic count

```js
for(let n=2;n<=20;n++){
 let s=0n;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)s+=1n<<BigInt(j-i);
 if(s!== (1n<<BigInt(n+1))-2n*BigInt(n)-2n)throw n;
 const lo=4n*((1n<<BigInt(n))-2n)-2n*BigInt(n-1);
 const hi=6n*s-BigInt(n*(n-1));
 if(hi<lo || hi>=3n*lo)throw [n,lo,hi];
}
```

## Three source-pinned archive mechanisms
* [Named child partitions in mixed-radix automorphism carries](https://github.com/eliottcassidy2000/math/commit/454498189624750d8e460ecbb63428e88a3e8651): size alone does not identify the underlying ordered mark. Here local pair swaps keep that mark even when a single aggregate sum would fail.
* [The second hexagon versus the coherent pentagon](https://github.com/eliottcassidy2000/math/commit/fc6e3d282d9543ae9057e7ffc952cc0a01d0c959): the two directions of an ordered comparison are independent compatibility tests. Here the zero, heavy-only, light-only words do not certify both-on gluing.
* [Berggren tetrahedron integral Smith factors](https://github.com/eliottcassidy2000/math/commit/14dde47216e4b9162efe26c2ada5127ada98fdee): a Boolean collapse hides actual integral volume; here the zero/one projected port signature hides branching volume and the simultaneous occupancy debt.

In the degree-nine clique-selector work for Erdős #151, this motivates charging the joint assignment through a clipped physical collar, not just checking each receiver independently. It provides no implication that arbitrary clique-selector links have such a positive-flow representation, and no resolution of #151.
