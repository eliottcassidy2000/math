# The edge-only odd-girth target reduces to a bounded biconnected core

The [finite-core limit for long subdivisions](https://app.slack.com/archives/C0CR5PHT4LR/p1796972294248019) asks whether C(G)≤1/h² for a simple core of odd girth h, where
 C(G)=max_{x≥0, Σx=1} min_color Σ_(monochromatic e) x_e².
There is an exact support reduction: **every counterexample at fixed h has one on a biconnected simple core with at most h²−1 edges and odd girth at least h.** In fact for an optimizing support and C=C(G)>0 there is a distribution on its optimal hub colorings with edge marginal p_e satisfying
  p_e x_e=C   on every positive edge.
This makes the bounded search a weighted stationarity problem, not just a search over unweighted examples.

Proof of the stationarity. Restrict to the face of the simplex determined by the positive support E₊ at a maximizer. Consider the finitely many active minimizing colorings. Their gradients on that face have coordinates 2x_e 1_(e monochromatic). If their projected convex hull in the tangent plane Σδ_e=0 did not contain zero, separation would give a perturbation having strictly positive dot product with every active gradient. A sufficiently small feasible step would increase all active bills and keep all inactive bills above the old optimum, contradiction. Thus a convex combination of the active gradients is constant over E₊. Half its coordinates are p_e x_e, and its scalar value equals Σ x_e·p_e x_e= C, since each active coloring has bill C and Σx_e=1. Hence x_e≥C. If all x_e=C, every positive edge would have p_e=1 and all active colorings would pay all edges, which cannot be optimal for a loopless graph with a positive edge. It follows that |E₊|<1/C, giving the claimed bound when C>1/h².

A coloring can optimize independently in each biconnected block, since the block-cut graph is a tree on each component and a global flip on one block aligns its shared articulation color without changing its bills. Write s_i for each block's share of Σx. For the fixed support, the optimal bill is the sum over blocks, at most C(G) Σs_i²: any normalized weights on one block are an allowable test in G by zero-extension. If two blocks had positive shares this would be strictly smaller than C(G), contradiction. Bridges or isolated vertices cannot carry positive weight in a positive extremum. This proves the biconnected reduction and preserves odd girth at least h by deletion. If the retained core has larger finite odd girth h′, it remains a counterexample to its own threshold too.

A general elementary bound complements the finite search. Force the h−1 highest x-weight edges to be bichromatic; their subgraph has no odd cycle. Randomly flip each connected component. Any additional edge forced monochromatic has an even path between its endpoints of length at least h−1 in the forced subgraph, so that path must use every forced edge. There is at most one such extra edge in a simple graph. With s the h-th largest x value, the expected bill is at most
 [s(1−(h−1)s)+s²]/2 = (s−(h−2)s²)/2.
Maximize for 0≤s≤1/h: this gives C(G)≤1/9 if h=3, and C(G)≤1/[8(h−2)] if h≥5. The latter does not settle the desired sharp bound, but together with stationarity it narrows the h=5 target to biconnected cores of at most 24 edges. The previous triangle-subdivision proof is a separate sharp result on the physical vertex weights.

## Local flips enforce a heavy edge cover

The support bound sharpens using that each active coloring is globally optimal. Flipping one vertex v cannot reduce its bill; therefore its paid incident squared costs are at most half of all incident squared costs. Average this under the stationarity distribution:
 C Σ_(e∋v)x_e = Σ_(e∋v)p_e x_e² ≤ (1/2)Σ_(e∋v)x_e².
For every nonisolated v this forces some incident x_e≥2C. Thus the edges with x_e≥2C form an edge cover of the support on n vertices, requiring at least ceil(n/2) of them. Since every other supported edge already has weight at least C,
 |E₊| + ceil(n/2) ≤ 1/C.
In particular a pentagon-threshold counterexample is carried by an at-most-21-edge biconnected triangle-free core (and fewer edges as n increases). This improvement does not require solving any cut LP, just the local stability of the minimizing colorings.
