# Sorting-fiber sharp bound from magnitude orders; odd cycle and unicyclic repair

Cycle 000145 (186/223). Pinned [source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000145-arbitrary-gates-superlinear-bound): read README and opening tex/bet.tex counting argument. Here the standalone problem is the size of a comparison fiber of a uniformly random labeled order, not a circuit lower bound.

## Exact magnitude-order formula

Let G be any finite simple graph, on n named vertices. For an orientation O of G, let L(O) be the number of total orders extending its comparisons (zero if cyclic). Take independent uniform random variables X_v on (-1,1), and orient edges from smaller to larger. For the random order pi of the magnitudes |X_v|, say v is active if it has a neighbor of smaller magnitude; let a(pi) count them. Define pi compatible with O when, for every v, all O-edges between v and its smaller-magnitude neighbors point the same way at v.

Then exactly

    L(O)/n! = E_pi [ 2^(-a(pi)) 1(pi compatible with O) ].

Proof: magnitudes almost surely differ, and their order is uniform, independent of the uniformly random signs. For any edge, the sign of the larger-magnitude endpoint alone determines the comparison, regardless of the smaller endpoint's sign. Each active vertex therefore gives one prescribed sign or an inconsistency. Conditional probability is exactly the displayed term.

Consequently every orientation satisfies the universal upper bound U(G)=E 2^(-a(pi)). It is attained precisely when every vertex is a source or sink (isolated vertices unrestricted). Sufficiency is immediate; necessity follows by putting a mixed vertex above all its neighbors in magnitude, with positive probability. Thus G is bipartite exactly when the bound is attained. In a connected bipartite graph with at least one edge the only maximizers are the two pure orientations; isolated vertices introduce no difference. This is a global comparison-fiber theorem, including graphs with arbitrarily many cycles.

## Odd cycles: exact first defect, all lengths

On a cycle a mixed vertex has one incoming and one outgoing edge. Its incompatibility occurs exactly when it is a local magnitude maximum. Every odd cycle has at least one mixed vertex; an orientation with just one exists at each vertex (two choices). If O has at least two mixed vertices, choose v,w from them. There are magnitude orders with w the global maximum and v the global minimum, giving strictly greater loss than the one mixed vertex v alone. Hence precisely the 2n one-mixed orientations maximize L at odd n. At even n there are precisely two maximizing pure orientations.

Let C_n(k) count circular orders of the n distinct magnitude labels modulo cyclic rotation having k local maxima. Local minima also number k, so a=n-k. Set P_n(t)=sum_k C_n(k)t^k. Then

    P_3(t)=2t,
    C_(n+1)(k)=2k C_n(k)+(n-2k+2) C_n(k-1).

Insert the largest new label in a circular gap: each of the 2k gaps adjacent to a peak replaces an old peak with the new peak; each other gap adds a peak. Removing the largest label inverts the insertion. By rotational symmetry the weighted loss from a specified mixed vertex is E[k 2^k]/(n 2^n). Thus the maximum number of orders is

    even n: n P_n(2)/2^n;
    odd n: (n P_n(2)-2P'_n(2))/2^n.

Exactly the odd-cycle price is a size-biased cyclic-peak derivative, not an independent per-bit error. Values for n=3,...,12 are 1,4,8,48,136,1088,3968,39680,176896,2122752. All 409,110 total permutations through sizes 3..9 were classified directly by their complete cycle orientation; the formula and counts of optimizing orientations match. (Sum of n! for n=3..9 is 409110.)

## Unicyclic graphs with an odd core

For any connected graph with exactly one cycle of odd length and arbitrary attached trees, every maximizing orientation has exactly one mixed vertex, on its cycle.

To prove this, start with an orientation O and choose a cycle vertex v mixed between its two cycle edges. Retain every direction incident to v. The graph G-v is a forest, and each tree admits two pure orientations. The two cycle neighbors lie in one path component, with an odd-length path between them (the cycle length minus two). Their opposite prescribed pure types are therefore consistent. The other neighbors of v belong to separate components and their prescribed pure types also extend. Choose these forest orientations, so no vertex except v is mixed. The compatibility event of the new orientation includes that of the original orientation, as the only retained local constraint is at v. If some other w was mixed, the event with w globally largest and v globally smallest is allowed by the new orientation but not the original. Hence the improvement is strict. This proves the claimed structural reduction, though attached asymmetrical trees can change which v and which incident orientations are optimal.

For an arbitrary odd unicyclic graph, the exact remaining objective is the finite magnitude-order sum over the candidate mixed vertex v and every assignment of its tree neighbors to the two types. It loses exactly the orders in which v has lower-magnitude neighbors of both types. All other vertices contribute the same weight 2^(-a). In particular the cyclic formula above provides an exact closed baseline, not a claim of a closed optimum for arbitrary decorated cycles.

## Crosswalk

* [March 25 S344 scheduling freedom](https://github.com/eliottcassidy2000/math/commit/84e630e495247c98bf03c9e1631c588ab17117b7) treats linear extension count as structural order entropy. The new formula gives its exact maximal fiber under a specified comparison mask; no identification of general DAG extension counts with Hamilton paths is needed.
* [March 7 S33 signed tournament Euler/zigzag count](https://github.com/eliottcassidy2000/math/commit/f27964da1ba246fac52878fc94519e6a3ffe1697) obtains Euler numbers from signed forward-edge permutations. Our cycle peak polynomial is a different statistic of the same orbit set, and its derivative gives the precise one-defect loss.
* [Satake phase minimum spanning tree](https://github.com/eliottcassidy2000/abstract-structures/commit/e9c728ac346795958ec0bec1909c5afc3529322c) optimizes ambiguity via sorted integer lcm weights. The present optimization is on a fixed graph and its possible orientations; the comparison mask cannot be replaced by sorted edge weights alone.
* [Peer cyclic port deadline](https://github.com/eliottcassidy2000/math/commit/809dcb0bbaf24c3a10f1c6e4ff6b00ac38ca46b3) uses uniform gap splits and cyclic peaks. The insertion recurrence and size-biased peak loss give an independent exact cyclic observer, and explain why the mixed comparison cannot be priced as a uniformly random unconstrained bit.

This offers a partial-comparison dictionary for tournament tilings: retaining only a sparse mask defines a poset rather than a full tournament. The extremal comparison fibers are proven; no general Chan–Pak or circuit conclusion.
