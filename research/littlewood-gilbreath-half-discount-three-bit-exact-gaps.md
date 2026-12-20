# Exact finite-discount gaps at the three-bit zero entrance

[Lagrange's oriented bracket](https://github.com/eliottcassidy2000/math/blob/1391b1b51ac749d87045efbe66f217c498238d59/research/lagrange-gilbreath-oriented-discounted-overlap-potential.md) gives 41/96 at the entrance 000, stride one and discount 1/2. The exact convex-hull optimum is **33/64**; a single tape pays **11/16**. Here the reference is uniform on the 16 edges, not a prime model.

## Capacity-sensitive dual and exact mixed certificate

For edge law P with out(P)−q in(P)=(1−q)δ_s, define g(u,v)=h(u)−q h(v). Any g≤1 gives the lower bound
```
TV(P,U) ≥ (1−q)h(s) − Σ_e U(e) max(g(e),0).
```
Indeed (P(e)−U(e))_+ ≥ g(e)P(e)−U(e)max(g(e),0) for P(e)≥0, term by term. Unlike the fixed bracket test, this uses nonnegativity and individual reference masses. It is also the full finite LP dual, by minimizing (x−U(e))_+−g(e)x over x≥0 on each edge. The infimum is −U(e)max(g(e),0) when g(e)≤1 and is −∞ otherwise.

Index the vertices 000,…,111 by 0,…,7. Edges are ordered by u then b in u→(2u+b) mod 8. At q=1/2 take h=(3/2,1,0,0,0,0,0,0). The positive g values are 3/4,1,1,1, so the lower bound is 3/4−(15/4)/16=33/64. For a matching primal take these integer edge masses divided by 960:
```
(60,450,120,105,0,60,60,16,0,0,0,47,0,34,8,0).
```
They sum to 960, twice each outgoing integer sum minus the incoming sum is 960 at 000 and zero elsewhere, and the total excess above 60 is 495. This edge law is realized by a randomized walk: use outgoing masses as transition proportions at each positive-outflow vertex. Its discounted occupancy solves the marked flow uniquely because q<1. Thus it lies in the convex hull of tape laws (equivalently their closed convex hull; the path-law image is compact).

## An exact single-tape result at half discount

More generally let the stride-one overlap vertex have L≥1 bits and be all zero. There are 2^(L+1) edges, each with uniform mass u=2^(−L−1). At q=1/2 the first L atoms alone weigh 1−2^(−L); they can hit at most L edges. Therefore the tape pays at least 1−(L+2)/2^(L+1) in TV. To attain it, append L ones, then L zeros, then zeros forever. The first L edges are distinct (their words strictly gain ones). No later edge repeats one of those ascending edges: the next L edges end in a zero, and the final loop is the all-zero edge, not an ascending edge. The first edge after the L ascending edges has mass u and is distinct from all remaining edges: it is 11…110. The later total mass is u, hence no other edge can exceed its uniform share. The only excess is exactly the first L atoms minus their L uniform shares. For L=3 the path begins 000→001→011→111→110→100→000 and remains there, attaining 11/16. This is sharp among unrestricted tapes, not an attainment claim for consecutive-prime windows.
