# Sharp even-width crown bound on the central cap slice

This proves a slice of the [all-width asymmetric frontier](https://github.com/eliottcassidy2000/math/blob/cc4100e272278d56de4a2e6f39205e2297f8ae41/research/gilbreath-crown-cap-box-rank-all-characteristics-asymmetric-frontier.md), with no enumeration in the width. For three colors, let K=2h≥4. Among complementary cap boxes whose row caps satisfy Σc_i=3h, the maximum product of hidden read ranks is U², U=binom(h+2,2)−3. Equality requires c to be a permutation of (h−1,h,h+1). The off-central cap sums are not covered.

Put d_i=c_i−h, so Σd_i=0 and |d_i|≤h. Write T=binom(h+2,2), and B(x)=x(x+1)/2 for x≥0. Substituting b_i=c_i−a_i converts a capped inventory into a composition of h with b_i≤c_i. A single violated cap excludes B(−d_i) points if d_i<0, and zero otherwise. Two violations are impossible: when d_i,d_j<0, c_i+c_j≥h because the third deviation is at most h. Thus the two box sizes are

    N_−=T−Σ_(d_i<0) B(−d_i),
    N_+=T−Σ_(d_i>0) B(d_i).

Every hidden read rank is at most its box size. If Σ B(|d_i|)≥7, the average of the two box sizes is strictly below U, so the product is strictly below U² without any marginal calculation. The sum can be at most 6 only for deviations, up to permutation and reversal, (0,0,0), (−1,0,1), (−2,1,1), and (−2,0,2). Indeed one deviation of magnitude at least 3 already costs six and needs a nonzero opposite deviation; with magnitudes at most two the four listed possibilities exhaust zero-sum triples.

For these four stencils the all-characteristic cap-rank formula gives the following, listed for the displayed deviation and its negative:
```
deviation       box sizes    ranks
0,0,0           T,T          T−4,T−4
−1,0,1          T−1,T−1      T−3,T−3
−2,1,1          T−3,T−2      T−4,T−4
−2,0,2          T−3,T−3      T−4,T−4
```
For direct substitution: with sorted c_1≤c_2≤c_3 all c_j<K, the free slope counts f_j in the cap-rank formula are max(0,d_1+d_2+2), max(0,d_1+d_2+2), max(0,d_1+d_3+2). The correction N−R is 1+Σ max(0,f_j−1)−1[some f_j=0]. At h=2 a cap of K can occur in the last two stencils or their reversals; the original clamped formula gives exactly the same ranks in the table. The near-balanced construction in the linked theorem attains the stated rank on both shores integrally.

The argument separates the ordinary quadratic cost of moving the caps from the integral marginal costs. On this slice the former rules out all but four fixed stencils, however large the crown. This is a finite support theorem, not a prime-adjacency result.
