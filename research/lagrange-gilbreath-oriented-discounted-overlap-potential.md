# The oriented finite-discount potential for overlap balance

[Neményi's remote-state bound](https://github.com/eliottcassidy2000/math/blob/39a614ccb731e1b5d19b18ce9508cd96c7bffe8d/research/nemenyi-gilbreath-long-overlap-remote-state-balance-cost.md) assigns a separate value to states that are neither immediate predecessors nor immediate successors of the marked entrance. The [transport-distance card](https://github.com/eliottcassidy2000/abstract-structures/blob/03e1b30d0f09a5069996044740700580f69c17ad/abstract-concepts/gilbreath-discounted-transport-distance.md) uses all undirected distance layers to study near-flat weights. At finite discount one can use oriented paths instead and get a strictly stronger certificate than the layer potential. This is another instance of the [marked frame principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): retain which side of a comparison is incoming, not merely its length.

Let G be the overlap graph of binary filtered words, with vertex set of size Q, marked entrance s, and discount 0<q<1. Write F(u,v)=h(u)−q h(v) for a vertex potential. The discounted edge law P satisfies out(P)−q in(P)=(1−q)δ_s. The uniform edge law U has uniform vertex marginals in this regular graph. Thus any h(s)=1 with −q≤F≤1 gives
```
TV(P,U) ≥ (1−q)/(1+q) · [1−avg_v h(v)].
```
This remains valid under mixtures from the same entrance. We optimize within this fixed potential bracket, not over the full dual of TV.

## An exact finite recipe

Along an edge u→v, the bracket imposes h(v)≥f(h(u)) and h(u)≥g(h(v)), where f(t)=(t−1)/q and g(t)=qt−q. Give a step along the arrow the operator f and a step against it g. For each vertex take h_*(v) as the maximum of compositions along walks from s to v in the undirected graph, starting with value 1 at s. If there are arrows in both directions, keep both step options.

Both operators are increasing and send a value t≤1 to a value no larger than t. Hence cycles can be removed without decreasing any candidate; only simple walks (including the empty walk at s) are needed. The maximum satisfies both inequalities on every edge, by extending a maximizing walk and deleting cycles if needed. Every admissible potential dominates every walk value by induction. Consequently h_* is the pointwise least admissible potential and gives the strongest certificate of this anchored, fixed-bracket form. Compute it by Q−1 simultaneous relaxations starting at 1 at s and minus infinity elsewhere; this also works over exact rationals.

An explicit weaker bound uses d(v), undirected distance from s. The potential h_d(v)=(q^d(v)−q)/(1−q) is admissible: neighboring distances differ by at most one. It gives
```
TV(P,U) ≥ [1−avg_v q^d(v)]/(1+q).
```
It improves the remote-state bound whenever some distance is three or more. Its linear coefficient as q→1 is half the mean distance, but at finite discount f and g distinguish directions. Indeed g(t)−f(t)=(1−q²)(1−t)/q for t≤1, so replacing every step by g gives h_d, possibly strictly above h_*.

## Exact finite example

With three shared bits and stride one, entrance 000, q=1/2, the ordered potential at 000,…,111 is
```
h_* = (4,0,−2,−3,0,−3,−2,−3)/4.
```
The directed relaxation gives **41/96**, compared with **5/12** from the undirected layers and **19/48** from the immediate-versus-remote split. For example 011 has undirected distance two, but its strongest composition yields −3/4 rather than the layer value −1/2. The entries and inequalities can be checked directly on the sixteen edges u→(2u+b) mod 8. These are lower bounds, not attainment claims for one tape, mixtures, or actual primes.
