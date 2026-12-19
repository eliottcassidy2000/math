# The tagged carry birthday threshold is 3^(r/2)

Retain N banks of the [tagged carry double-coset model](https://github.com/eliottcassidy2000/math/blob/f90985312466d52b799c296f0b63fefac2530d0d/research/tagged-carry-double-coset-depth-and-intersection-index.md). Independently sample b Haar presentations. At stage N−r draw an edge between two presentations with identical double-coset labels. This is an undirected comparison graph, not a tournament: ties produce cliques. The [two-point collision law](https://github.com/eliottcassidy2000/math/blob/5123b958f89d895ab9b8ae8752016fb0e2af84e1/research/tagged-carry-random-double-coset-nearest-match-law.md) gives
```
q_2(r) = 3^(-r) prod_(j<=r)(1+2·4^(-j)).
```
Write C for the limiting product. If r tends to infinity, r<=N, and b/3^(r/2)->a in (0,infinity), the number of collision edges tends to Poisson(C a^2/2). With probability tending to one all collisions are disjoint pairs. In particular the chance that some pair agrees at this depth tends to 1−exp(−C a^2/2). The deepest match among b presentations lies around 2 log_3 b, with the corresponding lattice extreme-value probabilities.

## All named collision moments

For v>=2 define q_v(r) as the chance that v independent labels all agree. The j-th bank has shell probabilities 2^(-1),...,2^(-j),2^(-j), the last for the collapsed class. Hence
```
s_v(j) = sum_(a<=j) 2^(-va) + 2^(-vj)
       = [1+(2^v−2)2^(-vj)]/(2^v−1);
q_v(r) = prod_(j<=r) s_v(j) ~ C_v (2^v−1)^(-r).
```
For any named family of edges, simultaneous collision forces every connected component to have a single common label. Its probability is the product of q_v(r) over nontrivial component sizes v. This is exact at finite N. For example the expected number of triples is binom(b,3) q_3(r), which tends to zero since 3^(3/2)<7.

To prove the Poisson limit, use factorial moments of the edge count. A list of m distinct edges with disjoint endpoints has (b)_(2m)/2^m choices; its weight is q_2(r)^m. This tends to (C a^2/2)^m. Every other list has a component of size v>=3. For each fixed component type its factor is O_m(b^v q_v(r)), which tends to zero for v>=3 because 3^(v/2)<2^v−1. The factors with v=2 stay bounded. There are only finitely many types at fixed m, so the factorial moments converge to those of the Poisson law. The same formulas give the finite joint expectations for any specified edge graph, without assuming pairwise independent edges.

## A whole depth clock, not just one threshold

Fix integer offsets s_1<...<s_k with 0<=r+s_i<=N. At level r+s_i examine pairs that still collide. The limiting nested counts are obtained from a first Poisson count of mean (C a^2/2)3^(-s_1) by retaining each pair independently with probability 3^(-(s_(i+1)−s_i)) from one level to the next. Equivalently the numbers of pair lifetimes in disjoint depth bands and the count surviving the top band are independent Poisson variables with means given by differences of the displayed means.

Indeed assign each edge to the unique band where it stops matching, or where it remains through the top cutoff. For disjoint endpoint pairs the band assignments are independent and have exact probabilities given by differences of q_2. For any factorial-moment term with an overlap, all edges must collide at least at the bottom cutoff, so its total contribution is bounded by the component estimate with r+s_1 in place of r. Thus the same factorial-moment proof works jointly. This distinction between the deepest collision and the full collection of pairs matters: at criticality the nonzero comparison is typically isolated, not a triangle needing three simultaneous perspectives.
