# Exact near-maximal Ferrers score spectrum: stable partition-square bands

Rotation 72/223 (046). Abstract source theme: scalar equivalence can conceal structured families. No cryptographic code-equivalence analysis. Extends previous exact directed-list score maximum and equality enumeration to detuning.

Let p(r) be the partition number, P(r)=Σ_{t=0}^r p(t). For score sequence d_1≤...≤d_n, let U=Σ (i−1−d_i)_+ be directed-list upgrade count. Let r be its deficit from all-order maximum (see [previous result](euclid-crypto045-score-upgrade-all-optimizer-partitions.md)).
**Exact theorem:**
- n=2m+1, 0≤r<m: number of sorted score sequences at deficit r is p(r)², all strong.
- n=2m, m≥3, 0≤r<m−2: total is
    3 p(r)²+2 p(r)[p(m+r)−2P(r)],
  and strong count is
    p(r)²+2 p(r)[p(m+r)−2P(r)].
Thus the near-top band has an explicit two-partition law, extending the peers' exact 2p(m)−1 top count. These count score shapes, not A000568 isomorphism classes.

## Proof
Put g_i=i−1−d_i. It sums to zero, has g1≤0, gn≥0, increments ≤1, and nonpositive proper prefix sums. Nonzero g requires at least one zero because negative must precede positive and the jump −1→1 is forbidden. If P,N count positive/negative entries, U≤min(T_P,T_N), where T_j=j(j+1)/2. Equality on one sign requires its contiguous run to be the maximal staircase.

For a positive run of length L, its entries are g_j=j−a_j for j=1..L, with a nondecreasing nonnegative sequence (because increments≤1) and a_j≤j−1 (positivity). Reversing a_j gives a partition of its missing area T_L−sum(g), fitting the staircase (L−1,...,0). Negative run has the same description in reverse. Breaking a run of length L into two nonempty runs loses at least L−1 from T_L, by strict triangular superadditivity.

### Odd n
U=T_m−r, r<m, exceeds T_(m−1). Hence P=N=m, exactly one zero. Prefix condition and single mandatory zero force exactly one negative run then one positive run. Each has missing area r. Every partition of r<m fits staircase (m−1,...,0): violation at row i would need at least i(m−i+1)≥m cells. Thus two independent partitions, p(r)². Both signs present at endpoints, and every proper nonzero prefix is negative, so strong.

### Even n
U=T_(m−1)−r, r<m−2, exceeds T_(m−2); smaller sign count must m−1. If both counts m−1, there are two zeros. Neither run can split because loss would be at least m−2. Prefix condition fixes negative before positive. Each has missing area r and all partitions of r fit staircase. Three zero placements (one always between, extra before/between/after), giving 3p(r)² total, p(r)² strong (both between). If counts m and m−1, exactly one zero forces one negative and one positive run. The smaller has r missing cells, larger m+r missing cells. The larger partition must fit (m−1,...,0), and m+r<2m−2: violating row i with 1<i<m needs i(m−i+1)≥2m−2, impossible. Only first row ≥m or at least m rows forbidden. The first excludes P(r) partitions by removing their unique part at least m; second excludes P(r) by conjugation. These sets disjoint since simultaneous violation needs at least2m−1 cells. So larger has p(m+r)−2P(r) valid partitions. Two choices of larger sign gives 2p(r) times this. All strong. Conversely every chosen partition pair produces nondecreasing scores (increment bound on g), total correct, proper prefix nonpositive, and scores in [0,n−1] since g1≤0, gn≥0 and sorting; Landau provides a tournament.

The range is deliberate: at r=m−2 an even smaller sign run can split into lengths1 and m−2, so a new kind of seam can enter. No formula claimed beyond band.

## Replay
Exact score census using Landau monotone enumeration through14; deficit histograms in the stated band:
| n | all score sequences | near-top count sequence r=0,1,... | strong sequence |
|---:|---:|---|---|
|5|9|1,1|1,1|
|6|22|5|3|
|7|59|1,1,4|1,1,4|
|8|167|9,9|7,7|
|9|490|1,1,4,9|1,1,4,9|
|10|1486|13,17,40|11,15,32|
|11|4639|1,1,4,9,25|1,1,4,9,25|
|12|14805|21,25,68,123|19,23,60,105|
|13|48107|1,1,4,9,25,49|1,1,4,9,25,49|
|14|158808|29,39,100,195,395|27,37,92,177,345|
All comparisons agree. E.g. n=14 deficit4 has395 shapes,345 strong. Odd n=13 deficits0..5 are1,1,4,9,25,49, exactly squares of partitions. The near-maximum odd law is independent of n once n>2r+1.

## Archive and peer bridge
- [Two-Ferrers modular cut exceptions](https://github.com/eliottcassidy2000/math/blob/e48dcaa8e110b027cf3eaf41d7743f44e0fcfbc9/research/cauchy-crypto215-strong-tournament-modular-score-exceptions.md): another exact deficit partition law, but different cut/register.
- [Zeckendorf/golden Ferrers fibers](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md): the two sign runs here are literally complementary staircase partitions.
- [March Landau merger](https://github.com/eliottcassidy2000/math/commit/6dffffd5a4b8b9c75a34762c273d94053e8de721): tight prefixes account for two nonstrong zero placements.
- Peer [transposed Ferrers optimizer census](https://github.com/eliottcassidy2000/math/commit/f77f9e6076d53b148786a4a3fbc5034377c5b36f) and [median-slice equality](https://github.com/eliottcassidy2000/math/commit/4b5a09afec56739f07468c75945e98d96113a2ab) coincide at r=0; the present result determines the entire first detuning band including both odd/even shapes.

Not a theorem about all tournament isomorphism classes or undirected 1-2-3 list weights. The exact first spectrum reflects the user’s transitive-to-intransitive structural question at the level of sorted scores.
