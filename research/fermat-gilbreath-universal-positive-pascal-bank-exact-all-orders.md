# The unique least universal positive Pascal bank, at every order

The [all-order extremal-row reduction and exact minima through 128](https://github.com/eliottcassidy2000/math/blob/b91fa89df5fff72a0d6a280c3ffbf72021efc97c/research/heraclitus-gilbreath-universal-offsets-all-order-reduction-minima-128.md) and [inverse slack certificate through 64](https://github.com/eliottcassidy2000/math/blob/a6cf2b77936e066b334c1d687a0f7f06f9a1dc04/research/gilbreath-positive-pascal-banks-orders-through-64.md) leave two finite checks. Both have an all-order proof using the ordinary forward differences of the *gaps*. This gives exact minima at every order and every prefix length, without an order cutoff.

Let x_0=0 and require each signed forward difference of order 1,…,R on every sorted subset to be at least 1. At endpoint j, order r≥2 takes its minimum at sites (0,…,r−2,j−1,j), provided the lower orders hold; use the linked all-order extremal-row lemma. Write E_r=Σ_(k=0)^(r−2) (−1)^(r−k) binom(r,k)x_k and T_r(X)=1+rX−E_r. The order-one threshold is 1+X. The unique minimal sequence is obtained from x_1=1, x_2=3 for R≥2 and

    x_j = T_min(R,j−1)(x_(j−1))       (j≥3).

For R=1 the answer is x_j=j.

## 1. Why the candidate is feasible, in all orders

First build the infinite ramp with r=j−1, without a cap. Put d_j=x_j−x_(j−1), μ_j=Δ^j x_0=Δ^(j−1)d_1. The defining equation is

    d_(n+1)=n d_n+1−μ_n        (n≥2).

The bound μ_n≤d_n follows by leaving its last term alone and pairing earlier positives with the following negatives. At a negative coefficient on d_i (i≤n−1), their binomial ratio is (i−1)/(n−i+1)≤(i−1)/2. The induction bound d_i≥(i−2)d_(i−1) pays this for i≥3; d_2≥d_1 pays it at i=2. If an initial term is left over it is negative. Thus d_(n+1)≥(n−1)d_n+1, closing the induction (d_1=1,d_2=2).

The other direction μ_n≥1 is important: the ramp must also pass the extra test of order n at its first possible endpoint. Directly μ_1,…,μ_5=1,1,1,5,13. For n≥6 substitute the defining equation for d_n into μ_n. Its first two terms from the right become 1−μ_(n−1). The remaining alternating sum is at least

    binom(n−1,2)d_(n−2) − binom(n−1,3)d_(n−3).

Indeed pair the remaining negative coefficients with the next positive ones, dropping only nonnegative contributions (and possibly a leading positive). Here the coefficient ratio at positive d_i is (i−1)/(n−i+1)≤(i−1)/3, covered by the same gap bound for i≥3 and by d_2≥d_1 at i=2. The displayed retained pair is at least (1/2)binom(n−1,2)d_(n−2), because d_(n−2)≥(n−4)d_(n−3) and (n−3)/(3(n−4))≤1/2. This is at least (n−2)d_(n−2)≥d_(n−1), the last inequality using μ_(n−2)≥1. Since μ_(n−1)≤d_(n−1), we get μ_n≥1.

Now the ramp equation and the definition of E_r give E_(r+1)−E_r=x_r+μ_(r+1)−1 for r≥2. Thus T_(r+1)(X)−T_r(X)=X−x_r+1−μ_(r+1)≥1 once X≥x_(r+1), since μ_(r+1)≤d_(r+1). Order 2 also dominates order 1 at X>0. At endpoint j this proves all orders through j−1, and order j is exactly μ_j≥1. When the ramp caps at R, the stored E_2,…,E_R do not change, because they use only the prefix through R−2. The threshold comparison still holds for increasing X≥x_R. The top affine tail increases since its first increment on the ramp was positive and each following increment multiplies by R. So the candidate passes all reduced tests at every length.

## 2. Why no early increase can improve a later site

For any feasible y, put nonnegative slack s_j on its selected binding row. The difference z_j=y_j−x_j satisfies the homogeneous ramp/affine equations with forcing s_j. Write e_j=z_j−z_(j−1). Initially e_1=s_1 and e_2=s_1+s_2. On the ramp,

    e_(n+1)=n e_n−Δ^(n−1)e_1+s_(n+1).

The very same positive-with-following-negative pairing proves Δ^(n−1)e_1≤e_n whenever the preceding lower gap inequalities hold. Therefore e_(n+1)≥(n−1)e_n+s_(n+1), closing the induction and giving e_j≥s_j. In the capped tail e_(j+1)=R e_j+s_(j+1)−s_j≥(R−1)e_j+s_(j+1), again giving e_(j+1)≥s_(j+1). All e_j are nonnegative, so z is nondecreasing. If any s_j is positive then every later z_i is positive. This proves coordinatewise minimality and uniqueness at the final span. It proves the needed inverse positivity in gap coordinates rather than certifying individual large triangular matrices.

## Scope and archive transfers

This optimizes the offset bank before [Banks–Freiberg–Turnage-Butterbaugh prime selection](https://arxiv.org/abs/1311.7003). It gives no occurrence height and no result at the leading Gilbreath wall. The [CRT endpoint pins](https://github.com/eliottcassidy2000/math/commit/8e76e8ef7c5b258482a862b30132800190bb597a) suggested replacing raw rows by consecutive differences, the [four-comb toothpick law](https://github.com/eliottcassidy2000/math/blob/2a9924cedca1f7e1a2665d4363835eb446efb2ff/01-canon/theorems/THM-1127-four-comb-toothpick-self-similarity.md) suggests proving the tail propagation separately from its seed, and the [all-prime guard phase distinction](https://github.com/eliottcassidy2000/math/commit/6c9df49fa7f8f2220c27ec1d2f3bb10871cd03f9) distinguishes a locally valid move from a full feasible placement.
