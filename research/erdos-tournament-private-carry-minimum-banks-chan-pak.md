# Minimum private-bit carry banks and a Chan–Pak bridge

[Hardy's marked tournament carry](https://github.com/eliottcassidy2000/math/blob/7d9c14e564563b135ea7870cd50ef3fe6ef765ef/research/hardy-gilbreath-private-bit-graph-and-tournament-closure.md) associates an independent fair bit to each arrow u→v, with carry term e_(uv) x_u(1+x_v) over F₂. Averaging over private bits retains exactly the assignments whose selected vertex sets are forward-closed. We ask which private bits can be discarded while preserving **every** retained assignment, not merely a low moment.

## Exact minimum and exact number of optimal banks

Order the strongly connected components C_1,…,C_r so every intercomponent arrow points forward. Write n_i for their sizes, and write h_i for the number of directed Hamiltonian cycles in C_i, counted as arc sets, with h_i=1 for singletons. Then the minimum number of retained private bits and the number of minimum banks are respectively
```
(r−1) + sum_{i:n_i>1} n_i,
(product_i h_i) · (product_{i=1}^{r−1} n_i n_(i+1)).
```

The forward-closed sets determine reachability exactly: u can reach v iff every forward-closed set containing u contains v (for the reverse direction use the closure of {u}). Thus a smaller bank works iff its arrows preserve all reachability. This also proves that retaining only the **same count** of surviving assignments suffices here: dropping arrows can only increase the survival family. Internal directed paths cannot leave a component and return. A nontrivial component therefore needs at least n_i arrows, and equality forces indegree and outdegree exactly one, hence a single directed spanning cycle. Such a cycle exists by Camion's theorem. A short proof is to take a longest directed cycle: any outside vertex with both orientations to the cycle could be inserted at a transition. Thus each outside vertex uniformly dominates or is dominated by the cycle. Strong connectivity forces an arrow from the dominated side to the dominating side, giving a two-vertex insertion, a contradiction. If just one side were present strong connectivity would already fail. Between each consecutive pair of components at least one arrow is required, since no other component can occur on a path between those two. One suffices, and there are n_i n_(i+1) choices. The choices are independent, proving both formulas.

Exact enumeration of all 64 labeled four-vertex tournaments and all their subbanks gives:
```
kind                 tournaments   survivors   minimum bits   minimum banks
transitive           24            5           3              1
triangle plus apex   16            3           4              3
strong               24            2           4              1
```
In particular the original 5/3/2 observer and its sparse realization are two different readouts of the same condensation.

## An exact Hamiltonian-path multiplicity inside the carry model

Given any nonempty tournament T, add two vertices a,b, with a→v→b for every old vertex v, and b→a. This new tournament is strong. Every Hamiltonian cycle must use b→a, since b has no other outgoing arrow. Cutting that forced arrow and removing a,b leaves a directed Hamiltonian path through T. Conversely every such path closes uniquely through b→a. By the minimum-bank theorem, the **number of minimum private-bit banks** of this augmented tournament equals the Hamiltonian-path count of T, exactly, with no multiplicity from rotation or choice of bridge. Enumeration verified the bijection on all 75 labeled tournaments of sizes one through four.

Thus the path counts occurring in the Chan–Pak problem are exactly the multiplicities of optimal carry observers on this marked subclass. The reduction does not prove a new count is realizable or solve Chan–Pak. It also does not interpret the private bits as independent properties of primes.
