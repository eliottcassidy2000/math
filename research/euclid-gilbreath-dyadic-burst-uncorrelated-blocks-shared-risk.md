# Dyadic-burst live credits can be uncorrelated and maximally dependent

[Weil's exact dyadic-burst model](https://github.com/eliottcassidy2000/math/blob/477dbd910782a00cd911a5e641def9f0f809d22f/research/weil-gilbreath-dyadic-burst-quadratic-fiber-credit.md) gives independently flippable low-address fibers once the suffix is binary. It also gives a clean joint law for any fixed collection of blocks when the append parities are sampled uniformly, and an exact test of when different live credits are independent.

For block j and low residue x, let S_j(x) be the excess of zeroes over ones before the flip. With independent fair signs ε_x for each fiber, the centered live counts are X_j=−Σ_x S_j(x) ε_x/2. Thus

    Cov(X_j,X_l) = Σ_x S_j(x) S_l(x)/4.
    E[X_j²X_l²] − E[X_j²]E[X_l²] − 2 Cov(X_j,X_l)²
      = −Σ_x S_j(x)² S_l(x)²/8.

The second identity follows by expanding the fourth moment: only paired indices survive, with the fully coincident case counted three times by the pairing formula instead of once. Consequently the counts for two blocks are independent **iff their nonzero-bias fiber sets are disjoint**. The same condition pairwise characterizes mutual independence of an entire block collection. Orthogonality of the signed fiber vectors only gives zero covariance, not independence; no quadratic-degree hypothesis is needed for this distinction. The joint characteristic function of the centered counts is the exact product ∏_x cos(Σ_j t_j S_j(x)/2), so factorization across fibers keeps the actual common phase.

## The marked prime block is an exact example

In Weil's 16-site block at address 16,208 after four unread appends to the coarse prefix through 386,119, the two 8-site halves have signed fiber profiles

    (0,−2,0,2),  (0,2,0,2).

Their centered counts are uncorrelated, with mixed fourth cumulant −4. But the joint (uncentered) support under the 16 equiprobable phases is exactly

    (4,2), (2,4), (6,4), (4,6), each with probability 1/4.

In particular when one half hits its worst case, the other is at its mean. The independent lower bounds add to 4, while the shared phase makes the exact guaranteed total 6. Computing covariance would miss the entire two-hit gain.

To replay, evaluate the Boolean polynomial with monomial masks 0,3,4,5,9,10 from the cited prime block at i=0,…,15. Add the bit f_(i mod 4) for each of the 16 flip vectors f. The probability reading is for uniform artificial parity phases; it is not a distributional assertion about future prime gaps. The support statement and worst-case credit do not require phases to be uniform.
