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

## The exact optima at q=1/2 in this chart

The 41/96 potential bound is not the full optimum. At the same three-shared-bit, stride-one, entrance-000 chart, the exact best TV is **33/64 for mixtures** and **11/16 for a single tape**. For comparison, the [two-shared-bit calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/58046c75b1205a5f9cd3351e1a3f49d8449cf6e6/abstract-concepts/shannon-gilbreath-two-shared-bits-exact-discounted-curve.md) has different active constraints.

**Mixture certificate.** Index the sixteen edges by e=0,…,15, with source floor(e/2) and destination e mod 8. A distribution P is specified by the numerator vector
```
960 P = (60,450,120,105,0,60,60,16,0,0,0,47,0,34,8,0).
```
Its mass sums to one; twice its outgoing numerator minus its incoming numerator is (960,0,…,0), giving the required marked flow at q=1/2. Every nonnegative flow with that identity is realized by randomizing outgoing edges in proportion to its outgoing masses: its vertex marginal is the unique solution to the discounted Markov conservation equation, uniqueness following from contraction by q. Summing min(P_e,1/16) gives 465/960=31/64, hence TV=33/64.

For the matching upper bound on the overlap mass, take vertex values g=(1,2,4,4,3,4,4,4)/2 and set f_e=g(source)−g(destination)/2. On all sixteen edges f_e≥0, and the sum of (1−f_e)_+ is 15/4. For any P_e≥0, min(P_e,1/16)≤min(f_e,1)P_e+(1−f_e)_+/16. Using min(f_e,1)≤f_e and marked balance, the sum of these terms is at most (1/2)g(000)+(15/4)/16=31/64, as needed.

**Single tape.** The first four edges have weights 1/2,1/4,1/8,1/16. They contribute at most four distinct caps of 1/16. The entire later mass is just 1/16, so the overlap mass is at most 5/16. Attain this by appending bits 0010 and then all ones from 000. The first four edges are 0000,0001,0010,0100, and no subsequent edge repeats any of these. Every first edge reaches its cap and every bit of tail mass counts, proving TV=11/16. The resulting gap between the two optima is 11/64, with no claim that an actual prime tape attains either extremum.
