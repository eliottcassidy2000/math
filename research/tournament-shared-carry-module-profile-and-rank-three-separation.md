# What two shared carry views know: exactly the module profile

[Gauss's shared-edge collision test](https://github.com/eliottcassidy2000/math/blob/4a4510893fe16ee13612658ee5dceda5492802c6/research/gauss-tournament-carry-score-blindness-shared-edge-panel.md) separates two size-five score twins. Its precise invariant is the module profile. In particular it still has a large blind spot: on indecomposable tournaments the fair-private-bit test is again score-blind, even with two separately tunable vertex biases. A third correlated view or a biased private register can see farther.

## Cut collisions are exactly homogeneous sets

Write C(S)=δ⁺(S) for the named outgoing arc set. If C(S)=C(T) and S≠T, incomparable sets are impossible: the arc between any vertex of S\T and any vertex of T\S lies in just one cut. For S⊂T write U=T\S. For every u∈U, equality requires u→S and (V\T)→u. Thus U is a module (each outside vertex has the same orientation to every u∈U), with S forced to be the common out-neighborhood N⁺(U) outside U. Conversely a nonempty module U gives exactly this unordered collision pair
[
(N^+(U),N^+(U)∪U).
]
This includes the singletons and the full vertex set. It is a bijection, not merely a count of cases.

With fair private-edge bits shared between views of independent vertex biases x,y, the expectation of the product of signs is the probability that the cuts agree. As a polynomial expanded in the unnormalized Bernstein basis x^i(1−x)^(n−i)y^j(1−y)^(n−j), its diagonal coefficients are binom(n,i), while the coefficient for i<j counts precisely the modules with |N⁺(U)|=i and |U|=j−i. This basis is linearly independent, so the full two-bias read is equivalent to those exact profile counts. In particular at x=y=1/2 the numerator over 4^n is 2^n+2 times the number of modules (meaning 2^n + 2·#modules).

## From modules to complete fiber size distribution

Each fiber is a chain in the inclusion order. Inside a collision interval S⊂T it has exactly one member per final-segment boundary of the ordered strongly connected components of the tournament induced on U=T\S. In fact an intermediate R=S∪B has the same cut iff no arcs go from B to U\B; in a tournament this is equivalent to B being a union of final components. Set M_s equal to the number of nonempty modules with s strongly connected components, for s≥1, and M_0=2^n. If F_j is the number of fibers of size j, then

    M_s = Σ_(j≥s+1) (j−s)F_j,      F_j = M_(j−1)−2M_j+M_(j+1).

Thus the full fiber-size histogram is a second difference of this module census. This describes true all-cut-equality tests with several masks; it does not say that the product of all their signs on **one** private panel detects all equality. For three or more views that product tests that their symmetric difference is empty.

## The smallest illustrative pair beyond pair collisions

In an indecomposable tournament of order ≥3, the only modules are the singletons and full V; the tournament is strongly connected (otherwise a nontrivial component, or a consecutive pair of singleton components, is a module). Consequently the two-fair-edge-view function with arbitrary common biases x,y depends only on the score multiset, just as the one-view function does. There are n+1 double fibers and all others are singletons.

For a concrete separation, index vertices 0 through 5 and give each out-neighborhood as a binary mask. Both tournaments
[
(42,16,3,6,13,30),qquad(52,17,2,7,12,30)
]
are indecomposable, have sorted scores (1,2,2,3,3,4), and give the same fair shared-edge read for every x,y. Their Hamiltonian-path counts are 31 and 29. Their unbiased two-view numerator is 78 in both cases. However, when three vertex masks each use bias 1/3 and share one fair private register, the third moments are respectively

    2853257 / 3^18   and   2857865 / 3^18.

At bias 1/2 the third moments still coincide. Alternatively keep two fair vertex masks and tune the common *private sign mean* z: the coefficient of z in the numerator with denominator 4^6 is 76 versus 72. This counts the pairs of cuts differing on exactly one physical arc.

These integer computations can be reproduced without an isomorphism oracle: check every nonsingleton proper mask U for homogeneity by testing whether each external out-mask meets U in either U or the empty set. Compute Hamiltonian paths by the usual subset-and-last-vertex recursion. For a cut mask C(S) give S weight 2^(6−|S|); the three-view numerator is `sum(w[S]*w[T]*w[U] for C(S)^C(T)^C(U)==0)`. The biased two-view coefficient is `sum(popcount(C(S)^C(T))==1 over all ordered S,T)`.

This refines the [atlas's named-view distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), the [tournament parity-cube obstruction](https://github.com/eliottcassidy2000/math/commit/e591eeb045e54fe9b907d4189a397488a9f1f3e0), and [Shannon's carry-overlap component rule](https://github.com/eliottcassidy2000/math/commit/a5fd0fa9764638926e8f03b59c6dde604a9bf06e). It is a finite shared-register theorem, not a prime-gap probability estimate.
