# Simultaneous positive filtering of a harmonic cluster: the sharp span

December 10, 2026. This answers one exact version of the open multi-ordinate question in [the rational GRH sign window](quadratic_grh_rational_geometric_filter_window_20261210.md). The harmonic-cluster result is unconditional Fourier analysis; using it for a prime sign remains conditional. No claim is made that any given character actually has exact harmonic zeros.

## Exact cost and unique minimum

For m≥1 and γ>0, a positive probability measure supported in a real interval of length L cannot annihilate all the frequencies γ,2γ,…,mγ unless

    L ≥ (2π/γ) m/(m+1).

The uniform measure on the m+1 equally spaced points with spacing 2π/((m+1)γ) achieves equality. Up to translation it is the only extremizer at this length. For m=2 the cost is 4π/(3γ), compared with 3π/(2γ) for separate matched pairs. For large m the common cost stays below 2π/γ while the separate cost is πH_m/γ.

## Proof: an explicit weighted moment on the arc

Center the supporting interval and scale to γ=1. If L≥2π there is nothing to prove. Put a=L/2, and write μ̂(j) for the moments on the arc [−a,a], so μ̂(j)=0 for 1≤|j|≤m. For Q(t)=Σ_(j=0)^(m−1) v_j e^(ijt) with Σ|v_j|²=1, integration gives

    ∫ |Q|² dμ = 1,    ∫ cos(t)|Q(t)|² dμ = Σ_(j=0)^(m−2) Re(v_(j+1) conj(v_j)).

The second expression is the quadratic form of the path tridiagonal matrix with 1/2 on each adjacent off-diagonal. Its lowest eigenvalue is −cos(π/(m+1)); an eigenvector is the alternating sine vector v_j proportional to (−1)^j sin((j+1)π/(m+1)). Since cos t≥cos a on the whole arc, using this v forces cos a≤−cos(π/(m+1)), giving the bound.

At equality the nonnegative integrand (cos t−cos a)|Q(t)|² has zero integral. In the arc it vanishes at the two endpoints and at at most m−1 other points, by the degree of Q. The equally spaced construction is supported on exactly m+1 points and satisfies equality, so these must be all the possible zeros. The moment equations at 0,…,m on those m+1 distinct points are a Vandermonde system, forcing its uniform weights.

## Perturbed ordinates and exact rational knots

Write h₀=2π/((m+1)γ). For the positive geometric factor with m+1 terms and log-spacing h, the critical-line value, after removing a phase, is

    ψ_h(ω) = (1/(m+1)) Σ_(j=0)^m exp(i(j−m/2)hω).

For reports γ_l near lγ, 1≤l≤m, the elementary bound relative to the exact zero at h₀·lγ is

    |ψ_h(γ_l)| ≤ (m/2) |hγ_l − h₀·lγ|
                ≤ (m/2)(h₀|γ_l−lγ| + |h−h₀| |γ_l|).

The first inequality follows termwise from |exp(iu)−exp(iv)|≤|u−v|. Choose h=log b for a rational square b arbitrarily near exp(h₀). The geometric polynomial still has all its Mellin zeros *exactly* on the critical line; approximate frequency matching does not introduce any off-line erasure. Thus a certified near-harmonic cluster meeting the displayed tolerance can replace the separate two-point factors by one packet of span close to the sharp cost. Products with the existing geometric remainder filter are legitimate, with the same positivity on the real Mellin axis and the same converse. This is a criterion for a cluster of reported ordinates, not evidence that such clustering occurs.

For a robust obstruction, suppose instead |μ̂(jγ)|≤ε for 1≤j≤m. The same centered polynomial gives |∫|Q|²−1|≤(m−1)ε and |∫cos(t)|Q|²+cos(π/(m+1))|≤m ε, since the Fourier coefficient ℓ¹ norm of |Q|² is at most (Σ|v_j|)²≤m. Therefore, for γL≤2π,

    cos(γL/2) ≤ −cos(π/(m+1)) + (2m−1)ε.

At approximate ordinates with |γ_j−jγ|≤η, replace ε by ε+Lη/2, by centering the support and applying the same termwise phase Lipschitz bound. This gives a quantitative check that near-harmonic tuning did not beat the fundamental scale by silently using a wider interval.
