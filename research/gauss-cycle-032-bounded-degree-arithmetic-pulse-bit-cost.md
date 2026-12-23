# Sharp depth-bit scale for bounded-degree tournament phase defects

Cycle 47/223, 000032 (source protocol excluded; manifest title only). Independent continuation of [unweighted marked tournament compiler](https://github.com/eliottcassidy2000/math/commit/ecb4cad7ff19061933ba57da03785ff9b9df045f).

Let f_p(k) be the normalized CMI of the unweighted graph-phase state of a marked graph of maximum degree Δ, i.e. the inversion graph of a tournament relative to a fixed total order. Every cut entropy G_S(k)=Σ_i(k−v_p(d_i(S)))_+ with nonzero integral Smith factors. We investigate a profile supported exactly at one depth K≥1 and one prime p, of height 1.

## Lower bound from curvature at the named depth
For k≥1, centered discrete second difference of a hinge (k−v)_+ is exactly 1[k=v]. Thus the second difference of f_p at K is −2, and the C,D cuts together must contain at least TWO factors of valuation K (two more than on AC,BC). Hence their joint determinantal divisor satisfies
p^(2K) ≤ D_C D_D.
For a 0/1 mixed-cut matrix of rank r with each row of weight ≤Δ, any nonzero r-minor has absolute determinant ≤Δ^(r/2) by Hadamard, and its determinantal divisor is a positive divisor of that minor. Since r_C+r_D≤|C|+|D|≤n−2 (all four legs nonempty),
n ≥ 2 + 4K log p/log Δ
for Δ≥2. For Δ≤1 no such nonzero pulse is possible. This proof is not tied to the compiler architecture and uses the curvature instead of a raw peak entropy bound. More generally if c_-(k)=max(0,−Δ² f_p(k)) then D_C D_D is divisible by Π_(p,k≥1) p^(k c_-(k)); likewise D_AC D_BC is divisible by the corresponding positive curvature product.

## Bounded-degree binary path compiler
The prior compiler can be upgraded to bounded degree by avoiding the high-degree common sink. To build an integer path count w>0 use even-length routes and an auxiliary tail chain t_j→z_j→t_(j−1) for j≥1 with unique path to t_0. Start with v_0→u_0→t_0 (count one). At each new binary digit b_j create v_j with two distinct length-two routes to v_(j−1), and if b_j=1 a third length-two route to t_j. Counts are a_j=2a_(j−1)+b_j. All paths to t_0 have even length; a new source with one edge flips sign when desired. Maximum in-degree ≤2 and maximum out-degree ≤3 (including the bit/tail joins). O(log(1+w)) vertices suffice. The unitriangular 0/1 matrix U=I+N has row weight ≤4 and column weight ≤3. Its required signed inverse entry is exactly ±w. In the auxiliary C-D bank the maximum degree is at most 5 including the one external attachment on either shore.

Now take the explicit five-original-site weighted graph from the 030 theorem with L=1 and multiply all its weights by p^(K−1). Its only nonzero profile is a unit pulse at K. Each weight is at most p^(K+2); there are a fixed number of edges. Its ordinary unweighted compiler adds O(K log p) sites at auxiliary degree ≤5. Each original site has at most four weighted neighbors and two auxiliary connections per neighbor, so degree ≤8. Therefore the optimal bounded-degree-8 vertex order to realize that exact isolated arithmetic pulse (at all prime powers, zero elsewhere) is Θ(K log p), uniformly in both K and p. The lower bound even applies to any degree-8 graph, not just to a graph with named bank geometry.

For a finitely supported nonnegative family, arbitrary disjoint such pulse graphs retain degree ≤8 and yield a finite tournament inversion graph with O(Σ_p,k k f_p(k) log p) sites. The curvature bound suggests minimizing a different budget than pointwise pulses: triangular tents pay only O(L log p) sites for L² total depth mass. The next useful optimization is to decompose observed profiles into pulses and tents according to second differences rather than raw heights.

## Three archive bridges
- [Sparse carrier determinant law and double-node cycles](https://github.com/eliottcassidy2000/math/commit/bb3baee4d9b1c38308cc710dc8f6548cf1e4868f): the tournament inversion carrier retains more than an edge budget.
- [March OCF depth–width carry obstruction](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a): a single high-depth mark can require large physical width; here a rigorous arithmetic bit-size lower bound.
- [Connected degree-eight repair and degree-four line dictionary](https://github.com/eliottcassidy2000/math/commit/46e3a5edf7958a9200bc94c36aebb5e60af8f610): bounded graph degree is a real restriction, not simply increasing tournament order.
- Peer [graded Boolean homology](https://github.com/eliottcassidy2000/math/commit/5ac13c8172c6ccabfe78bb1a599d93288e7c97f0) motivate tracking the named grade; the present central curvature locates the exact valuation instead of an Euler total.

Finite graph-phase model only; no absolute-shtuka or Gilbreath proof.