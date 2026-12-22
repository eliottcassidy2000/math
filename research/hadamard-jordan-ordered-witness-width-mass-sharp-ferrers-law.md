# Ordered witness widths: exact weighted Ferrers dimension cost

Extend [Shannon's half-endpoint charging argument](https://github.com/eliottcassidy2000/math/blob/8b7282dae8c9d11ef50af4914e50a54dc59c262c/research/shannon-a000568-infinite-adaptive-certificate-gap.md). The certificate packing intervals are the elementary spreads and contractions of valid Jordan ranks, as in [Kaczynski's dictionary](https://github.com/eliottcassidy2000/math/blob/10232db917e341786ca4f7f8ced22e9fa00e67e3/research/a000568-jordan-rank-exact-local-interval-certificate.md).

**Theorem.** Given any ordered width word w_1,...,w_d of positive integers, the smallest partition mass permitting d disjoint elementary witness intervals of exactly those widths in that left-to-right order is

    M(w) = sum_{i=1}^d (d-i+1) w_i + ceil(d/2).

Widths are the number of integer rank positions in each interval. The theorem is about a specified packing, not the minimum Hamming distance to every rival.

## Lower bound

Write each disjoint interval as [l_i,r_i], with width w_i and l_1>=1. Write P_i=sum_{j<=i}w_j. Then l_i>=P_(i-1)+1, r_i>=P_i. Charge half of each endpoint block's length to its interval. The two endpoints of a spread are l_i,r_i; of a contraction they are l_i-1,r_i+1. Either charge is (l_i+r_i)/2. The virtual-zero endpoint of contraction costs nothing. Shannon's endpoint proof guarantees no physical mass overcharged and at least Mmax/2 of unused mass at the largest occupied block Mmax>=r_d>=P_d. For completeness, a length can be used by at most one incident interval on each side unless a singleton spread [x,x] occurs, in which case two copies pay its two extra incidences. At largest occupied length at most one ordinary incidence or three singleton incidences can be charged, leaving half a physical block. So

    n >= sum_i (l_i+r_i)/2 + P_d/2
      >= sum_i (P_(i-1)+(w_i+1)/2)+P_d/2
       = sum_i (d-i+1)w_i + d/2.

Integrality gives the claim.

## Constructive equality: alternating glued endpoints

Place interval i at [P_(i-1)+1,P_i]. Use a contraction if i is odd, a spread if even. Adjacent endpoint blocks coincide:
- odd i: endpoints P_(i-1),P_i+1;
- even i: endpoints P_(i-1)+1,P_i.

Use the virtual zero as the first left endpoint. The physical partition consists of d blocks

    lambda_i=P_i+1[i odd], i=1..d.

Each odd contraction uses its predecessor's shared right block (or zero) and its own new block; each even spread likewise. If w_i=1 for an even i, its two endpoints are equal, but the list literally contains two copies, as required. Thus the packed intervals exist. The mass of this partition is sum P_i+ceil(d/2), exactly the lower bound.

This is the sharp geometry of a width-marked Ferrers staircase: every strip is paid once per later endpoint, with alternate seam +1 accounting for the only overhead.

## Consequences

* If widths are given as a multiset, arranging them in nondecreasing order minimizes mass, by swapping two out-of-order entries against strictly decreasing positive coefficients.
* For d disjoint witnesses of width at least h the minimum mass is h*d(d+1)/2+ceil(d/2), even when actual rivals with smaller supports remain. This is distinct from the [global Hamming separation law](https://github.com/eliottcassidy2000/math/blob/73943674f47e75202e1cf2c628b4fbe3cd56cc05/research/hadamard-jordan-rank-distance-separated-certificate-all-gap-generating-series.md): requiring ALL rivals to differ in >=h positions and C>=d costs (h+1)d(d+1)/2 for h>=3. The extra price is precisely d(d+1)/2-ceil(d/2).
* At width1 the theorem recovers the exact singleton mass floor((d+1)^2/2).
* The formal mass enumerator of ordered positive width words of length d, weighted by their sharp minimum M(w), is
    q^(T_d+ceil(d/2))/product_{i=1}^d(1-q^i).
  For multisets with optimal sorted placement, set each increment w_i-w_(i-1)>=0 (w_0=1). A unit increment affects an entire triangular suffix, weight T_(d-i+1), so the exact enumerator becomes
    q^(T_d+ceil(d/2))/product_{i=1}^d(1-q^(T_i)).
  These series enumerate width patterns by *minimum* realizing mass, not all partitions. The triangular rather than linear part sizes arise from sorting the same marked intervals, giving a literal polygonal-number connection.

## Exact replay

Enumerated 18,459 partitions through n=28, all 995,583 distinct-in-partition ordered disjoint interval packings (including non-maximal packings). Found 1,038 distinct ordered width words and the first mass of each exactly matched the theorem. The analytic construction works at all widths and dimensions.

## Three archived lenses

* [March S306 sqrt(2) staircase geometry](https://github.com/eliottcassidy2000/math/commit/41713632a3fb94cdbacbe04ed3bb3881b4af9a09) interprets the triangular area as a count of tiles. Here widths deform that same discrete triangle and exact endpoint correction survives.
* [Weighted Delannoy paths for the Ferrers five-slot limit](https://github.com/eliottcassidy2000/math/commit/90d7e500ef9eb6af3900c1acfd9a7345f1e449ab) motivates allowing different strip widths while keeping the physical path, not just total mass.
* [Shared endpoints in concurrent rail-gap tuple sieve](https://github.com/eliottcassidy2000/math/commit/cffb027b36537504659706454722cc080b42c71a) requires one charge per physical endpoint even if two constraints touch. The alternating spread/contraction stitches make this exact, with no duplicated mass ledger.

Not a statement about the unknown-partition adaptive minimax or a solution to prime distribution.
