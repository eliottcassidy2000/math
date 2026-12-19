# Exactly two dissenting paths in a signed Pascal rectangle

The [one-dissent result](https://github.com/eliottcassidy2000/math/blob/870bba57c7d45486d3586127d6c0949ec408c1b0/research/hardy-gilbreath-next-pascal-coefficient-single-path-dissent.md) has the following exact second step. Let M=binom(a+b,a) be the path count. For a,b≥2 the probability of magnitude M−4 relative to the probability of magnitude M in the freely signed model is:

* **1** when a,b≥3;
* **3** when one side is 2 and the other is ≥3;
* **7** at 2×2.

When min(a,b)=1 all routes have independent signs, so the corresponding probability is the ordinary binomial count (when M=4 count the tied minority only once). No real prime sign frequencies are assumed.

## Route graph criterion

The vertices are paths and the edges are single swaps of adjacent unlike steps. Label an edge by its diamond position. An assignment of negative paths is feasible iff the edge boundary of that set is a union of whole diamond labels. Necessity is immediate since the sign ratio for a swap is the sign ratio at the two intermediate vertices of its diamond. Conversely these diamond ratios can be prescribed independently: at any comparison level their edges join consecutive comparison vertices and form a path, hence any assigned ratios lift to vertex signs. Choose the global phase at the initial vertex to match one route; equality across every route-graph edge then gives the whole assignment. All feasible path-sign patterns have the same number of vertex-sign preimages.

A label at (x,y) has multiplicity binom(x+y,x) binom(a+b−x−y−2,a−x−1), and its edges are pairwise disjoint. Thus a set of two dissenting paths cannot have a boundary across any label of multiplicity ≥3.

If both sides are ≥3, no label has multiplicity 2: a factor 2 requires a 1-by-1 mixed prefix or suffix, while the other factor being 1 would force one side of the whole rectangle to be 2. Only the two singleton labels at the corner leaves are removable. The route graph is connected, and deleting its two leaf edges leaves a connected core with more than two vertices. The only pair is therefore the two isolated boundary routes; their two leaf edges are full labels.

For a=2, encode a route by (i,j), the counts of the other direction before its first and second marked steps, so 0≤i≤j≤b. The edges changing i from y to y+1 have label multiplicity b−y; the edges changing j from y to y+1 have label multiplicity y+1. For b≥3, retaining only labels of multiplicity ≥3 leaves the two isolated corner routes (0,0) and (b,b), a two-vertex component {(0,1),(1,1)}, its reflected partner {(b−1,b−1),(b−1,b)}, and one connected core (j≥2,i≤b−2) of size at least four. Thus the only candidates are the union of the two isolated routes and those two doublets. Each is feasible: its boundary uses both edges of the corresponding multiplicity-two label and any incident singleton label.

At a=b=2, the six routes are 00,01,02,11,12,22 in that encoding. The two crossed labels of multiplicity two are {01–02,11–12} and {01–11,02–12}; the other two labels are leaves. The allowed pairs are {00,22} and any pair among the other four routes (seven total). Since M≥6 throughout the thick cases, a two-route minority gives a unique two-element set for each global majority sign, so each count is directly the probability ratio.
