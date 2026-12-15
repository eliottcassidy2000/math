# Identical second moments can hide all the directed triangles

[Wang, Theorem 1.1](https://arxiv.org/html/2612.20263v1#S1.SS1), bounds the frequency-block second moment of the dyadic real-power phases for 0<θ<43/117. The paper combines derivative estimates, van der Corput transformation and a close-pair analysis; its discrepancy bound also uses pointwise information. The [random-arc consequence](https://github.com/eliottcassidy2000/math/blob/4337b37e783f0991510cdc67fcaa931bee82ae1f/research/real-power-random-arc-second-moment.md) forgets arrow directions. Here is a sharp obstruction to recovering the **number** of directed triangles, even when the entire second moment is supplied exactly. The [root-perspective card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) suggests what to keep instead: two named differences at one shared root, not just the lists of individual difference lengths.

## Four-point witness

Work on Z/13 and orient u→v when v−u is one of 1,…,6 modulo 13. Take
```
A = {0,1,3,9},
B = {0,1,4,6}.
```
On either set, each undirected circular distance 1,…,6 occurs once. The signed differences therefore contain each nonzero residue once, and zero four times. For μ_A and μ_B the uniform probability measures this gives equality of μ*tilde(μ), where tilde reflects the group. In particular |μ̂_A(h)|=|μ̂_B(h)| at every frequency (squared magnitude 3/16 at each nonzero frequency modulo 13). The induced tournament on B is transitive; the one on A has exactly two directed triangles, on {0,3,9} and {1,3,9}. This shows a failure even for an unrooted statistic; it is not merely global reversal or a relabeling.

Four points are minimal for this distinction among finite point sets on the circle with no antipodal pairs. With three points, if every consecutive circular gap is less than a semicircle, the three arrows go cyclically and the three shorter distances sum to one full turn. Otherwise the points fit in an arc shorter than a semicircle, and the three shorter distances sum to twice that arc's span, strictly less than a turn. With fewer points there is no directed triangle.

## Which additional read separates them?

Translate the discrete 7-site window uniformly. The sums, over all 13 starts, of M(M−1)…(M−j+1) for the occupancy M are
```
j              1   2   3
A             28  42  36
B             28  42  42
```
Thus a third moment at a single window length already separates them. More directly, the joint rooted count #{x : x,x+1,x+3 in S} is one for A and zero for B. The autocorrelation makes those two gaps look identical separately. The joint rooted count is a coefficient of the triple-correlation table: summing that table over clockwise gaps whose three lengths are below a half turn recovers the directed-triple count (count each cyclic triangle at its three roots). This identifies the required extra statistic, not a bound on it for the real-power sequence.

## The obstruction persists at every convolution depth and arbitrarily large size

For every j≥1 the Fourier magnitudes of μ_A^(*j) and μ_B^(*j) still agree, since each is the j-th power of the original magnitude. Therefore all rotating-location second moments of window reads agree at every length and convolution depth; even cross-covariances for differently shaped windows agree, since they depend on the same autocorrelation. Embed on the circle as 13th roots, or equivalently divide the positions by 13. One may also replace each point in both sets by the same M distinct offsets in [0,δ), with 0<δ<1/26. Convolving with that common offset measure preserves homometry. The arcs between different clusters keep their orientation because the original pair distances have margin at least 1/26 from a half turn; within a cluster the orientation is transitive. A triangle with two vertices in one cluster cannot be cyclic. Consequently the first enlarged set has exactly 2M³ directed triangles and the second has none.

This is an obstruction for arbitrary circles, not a counterexample to Wang's estimate or a claim that either set is sampled by the real-power phases. It also explains why an all-frequencies second-moment estimate does not supply the signed chronological comparison records of genuine Gilbreath rows.
