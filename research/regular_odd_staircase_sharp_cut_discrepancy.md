# Perfect degree balance has a sharp random cut-discrepancy scale

[Nemenyi's two-vertex tower](https://github.com/eliottcassidy2000/math/blob/33021f77fbff1e342b569b458b847ac17f20a66a/05-knowledge/results/nemenyi_exact_odd_tower_generic_and_circular_limits_20261212.md) gives a uniform random extension and a distinct circular construction, both regular at every odd stage. The random tower has a stronger finite-scale property: **its signed cut discrepancy is Θ(N^(3/2)) almost surely for all sufficiently large N**, including the near-regular even stages. This scale is asymptotically optimal among all tournaments. Its skew adjacency operator norm is also optimal, of order sqrt(N). Circular towers can retain discrepancy of order N² even with the same exact odd balance.

Define T_ij=1 if i→j, −1 if j→i, and zero on the diagonal. Let
```
D(T)=max_(S,T') |Σ_(i in S, j in T') T_ij|.
```
S and T' need not be disjoint. This is an unnormalized cut norm.

## Random extension: expose one leftover and a random pairing

On 2k+1 old vertices, add a→b. Let a beat a uniformly chosen k-subset of old vertices; b beats its complement. A convenient way to sample that subset is to choose one uniform old leftover, pair the remaining 2k vertices uniformly, and choose one endpoint from each pair by an independent fair coin. The chosen subset is uniform by symmetry of the entire procedure.

Fix a future odd size N and a specific cut (S,T') on those labels. Conditional on all leftovers and pairings, expose the independent fair endpoint coins. For old i the coefficient of the random sign σ_i=T_ai=−T_bi in the cut sum is
```
w_i = (1_S(a)−1_S(b))1_T'(i) − 1_S(i)(1_T'(a)−1_T'(b)),
```
so |w_i|≤2. One pair (u,v) contributes an independent symmetric term ±(w_u−w_v), of magnitude at most four. The leftover contributes at most two deterministically, and the internal arc a→b contributes at most one. Including a fixed finite seed, the conditional deterministic part is O(N), uniformly in the cut.

There are at most N²/8 coins through odd size N. For each, the exponential moment is bounded by exp(8λ²) (use cosh x≤exp(x²/2)). As a result, conditionally and hence unconditionally,
```
Pr(|cut sum| ≥ O(N)+x) ≤ 2 exp(−x²/(4N²)).
```
Taking x=4N^(3/2) and union bounding over the 4^N cuts leaves a summable failure bound. Thus D(T)=O(N^(3/2)) almost surely eventually. Adding or removing one vertex changes every cut by O(N), extending the result to the intermediate even orders without assuming those orders are regular. In particular the normalized cuts converge to the unbiased tournament limit.

## No tournament can improve the order

For any fixed N-vertex tournament take independent fair signs s_j. In any row Y_i=Σ_j T_ij s_j has second moment N−1 and fourth moment at most 3(N−1)². By the elementary second-moment inequality on Y_i², P(|Y_i|≥sqrt((N−1)/2))≥1/12. Therefore some sign vector s has Σ_i|Y_i|≥c N^(3/2). Choose row signs to match these Y_i. Decomposing both sign vectors into their positive and negative vertex sets expresses the resulting bilinear form as a signed sum of four cuts. At least one cut has size ≥c N^(3/2)/4. This is a universal lower bound; neither independence nor degree regularity is needed.

## Exact regularity does not force the cut limit

For contrast put a seed vertex on the circle and successively add antipodal pairs of distinct angles, orienting by clockwise distance <1/2 when not antipodal. A new vertex beats one of each old pair, so its comparison with the seed tells which of the two new vertices has one fewer old win; orient the new antipodal arc from that vertex to the other. Every old vertex beats exactly one new vertex, hence the odd degrees remain exactly regular. Take distinct representative angles equidistributed in a half circle, for example the fractional parts of successive multiples of any irrational scaled by 1/2, discarding the seed's collision if needed. Then pick two small fixed arcs in the first half circle, separated clockwise by less than half a turn, such that all cross arcs go forward. Each holds a positive fraction of all vertices and gives a cut of order N². This construction permits antipodal ties in the geometric rule but assigns each such arc explicitly, so no pair is left undefined.

Consequently the same parity seam supports very different asymptotic cut structure. The result says nothing about which extension rules a fixed Rule 30 or other deterministic clock will allow.

## Matrix strengthening: the skew operator norm is also optimal

The same exposure gives operator norm O(sqrt N) almost surely eventually. For real unit vectors x,y use the same coefficient w_i with indicators replaced by coordinates. Sum w_i² over all old ports at all stages: by (s−t)²≤2s²+2t² and by each stage using a disjoint new pair, this sum is at most 8. The conditional coin coefficients w_u−w_v therefore have total squared magnitude at most 16. For any fixed x,y the centered bilinear form has tail at most 2exp(−t²/32). The conditional deterministic skew matrix retains only a fixed seed, the internal new arcs and the two leftover arcs at each stage; its Frobenius norm is O(sqrt N). A 1/4-net of the real unit sphere has at most 9^N points by the disjoint-ball volume bound. For any matrix its operator norm is at most twice the maximum of the bilinear form on two such nets. Taking t=20 sqrt N, the union bound over the net pairs is summable. The lower scale sqrt(N−1) holds for every tournament because its squared Frobenius norm is N(N−1). At even size use the principal-submatrix norm bound from the successor odd stage.
