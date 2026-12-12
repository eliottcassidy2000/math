# Exact Hamiltonian-run saddle constant for any strongly connected quotient

This strengthens [Euler's Perron tilted estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797040810569759) from order of magnitude to asymptotic equivalence, for every interior vector of class sizes. It includes periodic quotients without a lattice-period multiplier.

Let D be the loopless adjacency of a fixed strongly connected quotient on r≥2 classes. Replace each class i by a transitive tournament on k_i labelled sites. Count Hamiltonian paths all of whose transitions between successive maximal class runs follow D (when the full blow-up uses exactly those cross arcs, these are all its paths). Let N=Σk_i, p_i=k_i/N. The result is uniform with p in a compact subset of the positive simplex.

Set E(z)=diag(exp(z_i)−1), A(z)=D E(z), and Φ(t)=log ρ(A(exp t)), with exp t coordinatewise. The unique positive critical point z=exp t satisfies Φ(t)=0 and ν=∇Φ(t)=αp, α=Σν_i. Let h,ℓ be the positive right and left Perron vectors of A(z), normalized by ℓᵀh=1. Define

    C = (1ᵀ E(z) h)(ℓᵀ 1),
    V_j = e_j − (p_j/p_r)e_r   (j<r),
    Q = Vᵀ (∇²Φ(t)) V / α.

Then the path count H(k) satisfies

    H(k) ~ (∏ k_i! z_i^(−k_i)) × C / [ ν_r (2πN)^((r−1)/2) √det Q ].

One may choose any class as r: the singled-out coordinate is only the pole integration direction.

## Critical point and positive curvature

The objective is to maximize p·t on Φ≤0. In the column log weights u_i=log(exp(exp t_i)−1), log spectral radius is convex by Hölder applied to sums over walks; its coordinate derivatives are strictly positive by the Perron eigenvectors. Each u_i is strictly convex, with second derivative the variance of a Poisson(exp t_i) conditioned positive. The chain rule therefore gives a positive definite Hessian for Φ. If one z_i escapes upward, a simple directed cycle through i forces the sum of the negative log weights at other vertices to grow at least linearly in max z_i. Since all p_i are positive, their negative t terms dominate the remaining positive t terms, which grow only logarithmically in max z_i. Thus the maximum is attained at a finite point: with all z_i bounded above, a coordinate tending to zero also sends the objective to minus infinity. Strict convexity and strict coordinate monotonicity give a unique boundary maximum and its gradient equation, with uniform compactness over compact interior p.

## Coefficient and residue

A maximal run on a fixed subset of a class is forced to use its transitive order. The run word determines the ordered partition of labelled sites, giving the exact exponential generating function

    Σ H(k) z^k / ∏k_i! = 1ᵀ E(z) (I−A(z))^(−1) 1

for nonempty words. The simple eigenvalue contributes a pole C/(1−ρ). There is no other pole on the critical polytorus: for any nonzero phase of a coordinate, the strict triangle inequality for exp(z_i)−1 follows from its positive coefficients at every exponent 1,2,… . Then |A|≤A(|z|) with a strict column, and irreducibility gives spectral radius strictly less than one. This is independent of the period of D. Likewise there is no pole if any coordinate lies strictly inside its critical circle and the others are at most on theirs.

Use the last coordinate to integrate the simple pole. For the first r−1 phases near zero, the implicit solution t_r=τ(t') of Φ=0 (analytically extended) yields the leading last-coordinate coefficient (C/ν_r) exp(−k_r τ), where the numerator and derivative are evaluated on that holomorphic pole branch. All other contributions are exponentially smaller: away from those first-coordinate phases, compactness gives a uniform slightly larger pole-free last radius, and inside a small phase neighborhood the larger contour encloses just the implicit pole. A branch evaluation at a complex point uses the analytic simple eigenvalue, not a complex spectral radius.

The remaining Cauchy phase is stationary at zero because ∂_j τ=−ν_j/ν_r. The implicit second derivative equals −Vᵀ(∇²Φ)V/ν_r, so the real quadratic term is −N θᵀQθ/2. Positive definiteness gives Gaussian scale N^(−1/2) in all r−1 phases. Integrating with (2π)^(−r+1) normalization produces the stated coefficient. These contour and Gaussian estimates are uniform for p on compact interior sets.

For a directed r-cycle with all k_i=k, z_i=log 2, C=r, ν_i=2 log(2)/r and the restricted Hessian gives the constant

    r^(3/2) / [2 log(2) (2π(1−log 2))^((r−1)/2)]

when the polynomial factor is expressed as k^(-(r−1)/2). For r=4 this is 2.155606828508289, exactly the [cyclic-run constant](https://github.com/eliottcassidy2000/math/commit/c9e3461b19e60bd3dac337818e7ceb91ca6f706c) obtained by Gauss from ordered partitions.

## Archive transfers

[Delayed cusp poles](https://github.com/eliottcassidy2000/math/commit/078ac6b72c7efe8d933c3ee9cbf9aeab7ab6f343) suggested separating the physical residue from potential off-axis translates. [Watson constant-term saddle](https://github.com/eliottcassidy2000/math/commit/3ecd34d411a75ff772399a102bdbd3bfe3736fbb) suggested the coefficient contour followed by Gaussian reduction. [Paley flip Hessian](https://github.com/eliottcassidy2000/math/commit/4f9b2e397d077e741aa6016c287b3ae970d6b587) suggested restricting the Hessian to what the fixed-balance constraint actually leaves observable.
