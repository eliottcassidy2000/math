# Exact signed prime covariance from one shared coupon board

December 10, 2026. [Shannon's missed-count observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796892985763019) removes the approximation in the [two-board survival-bit readout](harmonic_shared_center_coupon_covariance_prime_matrix_20261210.md). There is also an exact **one-board** matrix formula, even for overlapping windows and complex signed residue weights. It isolates the diagonal sampling noise from the actual prime covariance, with no small-intensity limit.

At a center x, take a finite set of eligible prime labels, each owning a disjoint set of j coupons in a box of size B. Draw n times with replacement and let U_p be the indicator that every coupon belonging to p was missed. Set
    a=(1−j/B)^n,     b=(1−2j/B)^n,
assuming B>2j and finite n. These constants may depend on x, as long as their values are known. Write D_w(x)=Σ_p w_p(x) for any deterministic weights at that center, supported on the observed prime labels. Keep the signed missed count K_w=Σ_p w_p U_p and, for a second set of weights z, the overlap mark J_(w,z)=Σ_p w_p conjugate(z_p) U_p. Then the exact one-board readouts are
    E[K_w/a | x] = D_w(x),
    E[(K_w conj(K_z) − (a−b) J_(w,z)/a)/b | x]
         = D_w(x) conj(D_z(x)).
Take center expectations and subtract the product of the mean readouts to recover the signed covariance. For disjoint windows or distinct residue classes the overlap is zero. For a whole residue-class partition, the same observed count vector supplies all diagonal corrections, so no second sample is needed.

Indeed E U_p=a and E U_p U_q=b for p≠q, by the disjoint coupons. Expanding the product yields the off-diagonal part b·D_w conj(D_z) and a diagonal excess (a−b) Σ_p w_p conj(z_p), measured without bias by J/a. The conditional covariance before this subtraction is exactly
    Cov(K_w,conj(K_z) | x) =
        (a−b) Σ_p w_p conj(z_p) + (b−a²)D_w conj(D_z).
Since b≤a², the variance of the first-moment normalized readout K_w/a is at most (a−b)/a² ·Σ_p |w_p|². This also holds for negative or complex weights; discarding the negative term is legal because it is (b−a²)|D_w|² in the variance. At fixed sampling intensity n/B and fixed j, the constants a and b stay bounded away from zero. The exact correction therefore does not require amplifying an arbitrarily rare survival bit.

## Higher marked comparisons and different coupon tiers

For disjoint observed categories C_i (which can include overlap atoms of several windows), suppose each label in category i owns j_i coupons, and let M_i and K_i be its prime count and missed count. For a multi-index r_i, with total coupon request J=Σ_i r_i j_i≤B,
    E[ Π_i (K_i)_(r_i) | x ]
       = (1−J/B)^n Π_i (M_i)_(r_i).
Every term chooses distinct labels from the disjoint atoms and exactly J disjoint coupons. When J<B the multiplier is positive and can be divided out. Refining overlapping windows into disjoint atoms and then recombining by the multinomial falling-factorial identities gives every mixed moment whose coupon request remains below the box. If B or n varies with x, divide by the known multiplier pointwise before taking the center average.

An optional Poisson number of draws with mean λB makes the missed labels *conditionally independent*: Poisson splitting gives independent counts for individual coupons, so each j_i-label is retained in the missed ledger with probability exp(−λj_i). The same overlap subtraction then becomes the usual Bernoulli thinning correction and the factorial multipliers separate by category. Neither implementation discovers primes without reading them, bounds the prime covariance, or turns the fixed-character estimate into a zero theorem. Its point is to keep the necessary comparison while discarding the full coupon record.
