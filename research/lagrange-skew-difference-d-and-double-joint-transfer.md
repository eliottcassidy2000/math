# Two states suffice for the joint difference histogram at d and 2d

Let S range over skew subsets of a finite odd abelian group G. Put N_d=|S∩(S+d)|. For named d of order l≥3, let h=(l−1)/2 and g=|G|/l. With states 0 and 1, take

    M(z,y) = [[y,z],[1,zy]]
    B_l(z,y) = tr(M(z,y)^l) − tr(M(−z,y)^l)
    A_l(z,y) = 2(1,z) M(z,y)^(h−2) (y,1)^T    for l≥5,
    A_3 = 2.

Then the exact joint counting polynomial is

    Σ_S z^N_d y^N_(2d) = A_l(z,y) B_l(z,y)^((g−1)/2).

This answers the [joint histogram question after the fixed-direction theorem](https://github.com/eliottcassidy2000/each-problem/commit/81966e7a031495b4783aea99e8820eaf3285226a).

## Local coordinates

On one nonzero coset in a negation pair, let u_i indicate equality of bits at cyclic positions i,i+1. Negation complements the membership bits and reverses the cycle. Hence the combined d-read of the two cosets is Σ u_i, and the 2d-read is Σ [u_i=u_(i+1)]. A binary word on the odd cycle gives an odd number of equalities, and each allowed equality word reconstructs exactly two binary words. The trace counts marked cyclic words, without dividing by l. Subtracting the trace at −z enforces odd weight and pays the reconstruction factor two.

On the zero coset write the free membership bits at d,2d,…,h d, and let u_1,…,u_(h−1) be their successive equalities. The first bit is free, so each equality word has two lifts. The d-read is Σ u_i. The distance-two edges internal to the halves contribute Σ_(i=1)^(h−2) [u_i=u_(i+1)]. Edges touching zero contribute nothing. The edge from −d to d has complementary endpoints. The remaining seam edges are (h−1)d→−hd and hd→−(h−1)d, and exactly one contributes when the last two free membership bits disagree. This gives the terminal weight y^(1−u_(h−1)). At l=3 the zero coset gives no contributions in either direction. The coset factors are independent under the uniform measure.

## A covariance that lives entirely at the seam

For l≥5, every set of at most three distinct equality bits in a paired coset is uniformly independent, even with the whole-cycle odd constraint. Each u_j has zero covariance with [u_i=u_(i+1)], including when j is one of the two endpoints. Thus a paired coset contributes zero covariance to the two reads. On the zero coset the free equality bits give the same cancellation in the interior, but Cov(u_(h−1), 1−u_(h−1))=−1/4. Consequently

    Cov(N_d,N_(2d)) = −1/4,      Corr(N_d,N_(2d)) = −2/(|G|−3)    for l≥5.

Here each variance is (|G|−3)/8, either directly from the marginal count or because both directions have the same order and an odd-conditioned length-l binomial has its first two moments unchanged for l≥3. At l=3 the two directions are negatives, so the two random variables are identical and their covariance is their variance, including the zero-variance n=3 case.

## Replay and scope

On all skew sets for each of 94 named directions across cyclic orders 3 through 17 (odd only), C3×C3, and C3×C5, checked the transfer at (z,y)=(2,3),(3,2) and the covariance for l≥5 using exact integer sums. The cofactor proof supplies all coefficients, not just the two evaluations. This is uniform sampling of skew sets, not a joint prime-gap, homology, or Collatz assertion.

The [Plasma random-cut entropy comparison](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L394-L430) controls a finite-window endpoint loss by chain rule before taking a limit. The analogy is to keep the terminal register until the end. It does not transfer the independence of the skew equality bits to long parity words.
