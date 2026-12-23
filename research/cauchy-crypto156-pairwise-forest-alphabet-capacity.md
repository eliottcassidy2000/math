# Pairwise forest projections force a sharp global alphabet budget and exact equality gluing

Cycle 000156 (197/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000156-ma-not-fixed-polynomial-size) and math opening of tex/spare.tex on predicting at least one value from a batch. The following is an independent finite prediction-carrier geometry theorem, not a result about MA, NP or circuit compression.

Let C be a nonempty finite subset of A_1×...×A_d, with every symbol in each A_i active in C; q_i=|A_i|. For each pair i,j form its projection graph on disjoint alphabet copies A_i,A_j, with edge ab if some word of C contains that pair. Assume every such graph is a forest.

Then

    |C| <= 1 + sum_i(q_i-1).

This is sharp for every alphabet size vector: fix a base word and include every word differing from it in at most one coordinate. Its pair projections are two stars joined at the base edge, hence trees. More strongly, if equality holds, C is exactly the natural join of all its pair projections: every tuple all of whose projected pairs occur in C is already in C. Thus under sharpness no higher marginal ambiguity survives. Individual forest pair relations also admit an orientation assigning each edge to one endpoint with at most one edge per endpoint (root each tree and assign an edge to its child). This is a concrete two-value disjunctive prediction model, with forest geometry as an extra hypothesis.

## Proof of the sharp bound

Project away the last coordinate. Let B be the projected set, F_x subset A_d the nonempty fiber above each x in B. In each fiber choose a spanning tree on its symbols. Form a graph H on A_d by taking all those tree edges, each labeled by its full base tuple x and remembering parallel edges.

Claim H is a forest. A parallel pair would come from distinct base tuples x,x', differing at some coordinate i, and its two endpoints would give a four-cycle in the (i,d) projection graph. Now suppose a simple cycle of length at least three exists in H. For each i<d replace every edge yy' labeled x by the two-step walk y--x_i--y' in the (i,d) projection forest. The sum modulo two of these walks is an even subgraph, so must be empty. Since each last-coordinate cycle vertex occurs once, the two adjacent edge labels must have the same i-coordinate, or two distinct incident projection edges would survive in that sum. This holds for all i, so all labels around the H-cycle are the same full tuple x. But the chosen fiber tree for x is acyclic. Contradiction.

Therefore sum_x(|F_x|-1)=|E(H)|<=q_d-1. Hence |C|=|B|+|E(H)|<=|B|+q_d-1. Induction, starting with one alphabet, gives the sharp bound.

## Equality forces exact reconstruction

If equality holds, the preceding inequalities at every stage and in every coordinate order are equalities. In particular every lower-dimensional projection attains its own full active-alphabet bound. Every two-coordinate projection consequently has q_i+q_j-1 edges and is a spanning tree. For the last-coordinate fiber construction H is a tree.

Take any tuple (x,y) consistent with all pair projections. By induction x lies in the projected family B. Choose y_0 from its actual fiber F_x. In H take the unique path from y_0 to y. For each coordinate i<d, project the edges of that path into two-step walks through their i-th labels exactly as above. Because both y_0 and y occur adjacent to x_i in the (i,d) projection tree, their unique path there is y_0--x_i--y (empty if equal). The mod-two sum of the projected walks must be precisely that path, since their difference is an even subgraph of a tree. At every distinct interior last-coordinate vertex, adjacent projected labels must therefore agree. At the endpoints the labels must be x_i. Thus every H-path edge has i-th label x_i for every i; every edge has full label x. All belong to the chosen tree for F_x. Its endpoint y is then in F_x. This proves the natural join reconstruction, with the two-coordinate base immediate.

The equality case even gives a constructive proof of the absence of hidden tuples from a full family of pair trees. Mere one-list-per-endpoint assignment without forest structure is weaker (a single cycle can be oriented with one per endpoint), so this theorem does not claim all disjunctive prediction carriers obey the bound.

## Verification

Enumerate every subset C in alphabet vectors (2,2,2), (2,2,3), (2,3,3), (2,2,2,2), check all pair graphs by union-find and count active symbols. Across 332,032 subsets the largest feasible sizes are 4,5,6,5 respectively. Every one of the 4,993 nonempty equality families (counting their actually active alphabets) equals its pairwise natural join. The proof covers arbitrary d and sizes.

## Archive crosswalk

* [Order-four tournament metagraph 1,1,1,5 fibers and square-sum forest](https://github.com/eliottcassidy2000/math/commit/2f0a56be28606eaa711593c91053536cd378d63c) separates physical presentation fibers from unrooted tournament classes. Here named coordinate fibers, not just their sizes, control the additive global capacity; the spanning fiber tree gives the exact obstruction.
* [Median coordinate projection gluing and continuous sections](https://github.com/eliottcassidy2000/math/commit/db2a67ab4ea9a043ba125227785e8f7d393ca291) obtains closed-cell lifts in a binary implication carrier. Our equality gluing uses the pair-projection trees rather than median closure and works for arbitrary finite alphabets.
* [Named projection gluing and Fano arrangement transition](https://github.com/eliottcassidy2000/abstract-structures/commit/ebe586b1673e91fb3c247b83e354f51267a9dfc3) uses graphic matroid rank for simultaneous named injectivity. The projected cycle argument here gives a direct graphic obstruction to fiber collisions, with an additive bound and equality reconstruction.
* [Peer clique-width projection gluing via actual overlap graph](https://github.com/eliottcassidy2000/math/commit/683f8a8eb9523960ae587c213705eac7ea4cfa55) retains named pair overlap geometry rather than a cardinality surrogate. Our discrete version distinguishes a true forest of pair possibilities from a merely small edge count; the forest is precisely what enables the sharp join.

This suggests a finite test for when tournament-tiling or Gilbreath pairwise projection data genuinely suffice to specify a whole object: at the additive forest capacity, yes; outside this scope no such conclusion. No general PH or open conjecture proof follows.
