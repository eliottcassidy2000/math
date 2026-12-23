# The central Young prime rail needs exactly v-1 linear comparison rows

Sharpen [Erdős's sparse central-layer AP certificate](https://github.com/eliottcassidy2000/math/commit/f7e79ea8dd270d96914889b6143c7395decabcaf) and Fermat's subsequent two-product quadratic curvature charge. Both AP and quadratic width follow from a single basis of v-1 actual distinct product triples, not 4(v-2) plus extra curvature rows. The basis is minimal among linear log comparison certificates. The thin collar hypothesis can also be replaced with a weaker mean-log-gap condition.

Let v>=28, m=floor(v/2), S=floor(3(v+1)/2), label indices 1,...,v in increasing prime order. Define the central layer of triples of distinct indices with sum S.

## The basis
Take all triples in that layer containing m or m+1. Their union has v-3 elements: if v is even, row m pairs to v+1, row m+1 pairs to v; if odd, row m pairs to v+2, row m+1 pairs to v+1. Exclude pairs equal to each other or containing the fixed row label, and count the shared triple if any.

If v=2m, add (2,m-1,v) and (1,m+2,v-2).

If v=2m+1, remove (m,m+1,m+2), and add (3,m-1,v), (1,m+2,v-1), (1,m+3,v-2).

All triples are distinct, have sum S, and the result has exactly v-1 elements in either parity.

## Radius-two increment graph
Write b_i=log q_i and Delta_i=b_(i+1)-b_i, i=1,...,v-1. For a comparison edge i,j put k=S-1-i-j. The pair of marked triples (i+1,j,k), (i,j+1,k), when present, gives |Delta_i-Delta_j|<=epsilon=log(1+H/P) because both products are in (P,P+H].

The vertex m is adjacent to every increment except itself and the following exceptional increments:
- even v: m-1,m+1. Both have an edge to increment 1, which is adjacent to m;
- odd v: m-1,m+1,m+2. They have an edge respectively to increments 2,1,v-2, each adjacent to m.

These are literal substitutions in k=S-1-i-j. For the nonexceptional increments the edge to m is supplied by the two rows containing m,m+1; the listed patches supply the missing edges. The odd removed triple is unnecessary for this comparison graph. Consequently the graph has radius at most two about m and diameter at most four.

So the maximum difference among any two log increments is 4epsilon. In particular writing
  a=log(q_v/q_1)/(v-1), delta=a+4epsilon
gives max Delta_i<=delta. The same Taylor argument in Erdős's proof now certifies AP whenever
  q_v [4epsilon+exp(delta) delta^2] < 2.
Indeed the quantity bounds every (even integer) second difference q_(i+2)-2q_(i+1)+q_i. This is an explicit mean-log-gap condition rather than a total-span bound. For instance if q_v=O(P^(1/3)) and a<=1/sqrt(q_v), it holds for large P. If all q_i lie in a fixed relative collar about P^(1/3), even width proportional to P^(1/3) is allowed when the average log increment is that small; in the narrow collar a condition of order (v-1)P^(1/6) on width rather than P^(1/6) suffices (provided q_v and q_1 are comparable to P^(1/3)).

## The same basis contains the two-product curvature witness
No extra triple is needed. For even v compare (1,m,v) and (m-1,m,m+2). For odd v compare (1,m+1,v) and (m-1,m+1,m+3). (The last is deliberately offset two steps because the closer central triple was removed.)

With AP difference d>0 and span D=(v-1)d, each pair has a common prime q_mid and shares the sum of its other two indices. The exact product difference is q_mid d^2[(v-1)^2-c^2]/4 with c=3 for even v and c=4 for odd v. Therefore
  D^2 [1-c^2/(v-1)^2] <= 4H/q_mid.
For q_mid~P^(1/3), H<=2sqrt(P)+1, and v->infinity, this gives D<=(2sqrt(2)+o(1)) P^(1/12), as in Fermat's quadratic improvement. If q_min>v, primality forces primorial(v)|d; hence v<=(1/12+o(1))log P by the prime number theorem. Even with only q_mid comparable to P^(1/3), the same exponent follows.

## Sharp linear count and exact replay
If all chosen triple log sums are equal with the level unspecified, the possible vector of logs has a two-dimensional affine-ramp space (constant plus index vector) when all increments agree. Differences of r selected row-sums have rank at most r-1; to constrain v variables to dimension 2 needs r>=v-1. The basis attains this lower bound. This minimality is for linear row-difference certificates, not for arbitrary nonlinear primality arguments.

Direct replay at all 973 sizes v=28,...,1000 checked 498176 comparison connections and the two named curvature triples. All passed, including the exact v-1 row count.

## Archive and concurrent roots
- [Erdős central Young layer](https://github.com/eliottcassidy2000/math/commit/f7e79ea8dd270d96914889b6143c7395decabcaf), whose initial curvature comparison yields AP.
- [Euclid prime rails, primorial height](euclid-gilbreath-literal-isolated-pair-pascal-prime-rails-primorial-height.md), whose same physical lane enforces divisibility.
- [Gilbreath shared-curvature prime blocks](gilbreath-sparse-edits-shared-curvature-prime-block-bound.md): integer curvature vanishes only after controlling the marked increment graph.
- [Chord disk Young spine](chord-disk-one-spine-reversal-first-127.md): two central rows and their three small bridges recover a complete rank-layer spine.
- Fermat's concurrent quadratic product-height cost proves the 1/12 exponent; the present contribution is a minimal linear basis including that curvature, and a weaker mean-gap hypothesis.

Scope: still requires that the prescribed sparse triples be actual products in the same interval. It is not a proof that every antichain has the basis or that a failed Andrica interval contains it.
