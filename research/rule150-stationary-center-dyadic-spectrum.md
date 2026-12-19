# The dyadic spectrum of every finite-seed Rule 150 stationary center

Every nonconstant stationary center from a finite Rule 150 seed has a nonzero Fourier line at **every reduced dyadic frequency of denominator at least 2M**, for any dyadic M larger than its seed radius. The **total squared amplitude** at denominator D≥2M is 8b/(9D), where b is the number of the M sections that vary. Thus every next octave has exactly half the previous octave’s mass. For the balanced seed {1,2,5}, M=8 and b=4, so the first full octave has mass 2/9 and all octaves above denominator 8 together have mass 4/9.

## Construction and exact lines

Use the [residue decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/ebdebb4926d2ecb44e0004b1894abc2b1e587c3d/abstract-concepts/rule150-stationary-center-aperiodicity-and-exact-balance.md): on t=Mn+r the center sign is either a fixed sign a_r or a sign p_r times σ(n)=(-1)^v₂(n+1). Set p_r=0 on fixed sections and write P(X)=Σ p_r X^r. Thus b=Σ p_r². A seed with nonconstant center has P≠0. See also the [exact lag calculation for {1,2,5}](https://github.com/eliottcassidy2000/math/blob/c2696f385171876b0bf5249470bd9d4ee1b3f774/research/rule150-balanced-stationary-center-exact-correlations.md).

For θ=a/D with D=M·2^k, k≥1 and a odd, define z=exp(−2πiθ). The mean Fourier coefficient (mean of the sign multiplied by z^t) is exactly

    (4/(3D)) (−1)^k z^(−M) P(z).

Indeed each fixed section has zero mean at the induced quotient frequency. On a variable section use σ and the quotient exponential. The valuation cylinders j<k−1 cancel individually. The cylinder j=k−1 has density 2^(−k) and contributes phase −exp(2πia/2^k), times (−1)^(k−1). All cylinders j≥k have phase exp(2πia/2^k), times the averaged signed mass (−1)^k 2^(−k)/3. Sum and divide by M. Every line is nonzero since the minimal polynomial of z has degree D/2≥M, while deg P<M.

At denominator dividing M the coefficients are the ordinary M-point discrete Fourier transform of the section means, normalized by M. At all other frequencies the coefficient vanishes: approximating σ by ignoring v₂≥J gives a periodic dyadic sequence differing on density at most 2^(−J). The approximants converge in mean square, so their finite Parseval identities also establish the purely discrete spectrum for the time-averaged autocorrelation, with no residual continuous part.

## Mass and what one octave can distinguish

Over the D/2 odd numerators, cross terms z^(r−s) sum to zero unless r=s, since |r−s|<M≤D/2. The squared coefficient sum is therefore exactly 8b/(9D). The **total** for D>M equals 8b/(9M), also the within-section variance obtained because σ has mean 1/3. Octave totals only record b; they forget the sign arrangement.

A stronger read retains all the individual powers at one denominator D≥4M. Once rescaled by (3D/4)^2, these are the values of P(z)P(z^−1) on the odd frequencies, and its Laurent coefficients are uniquely recovered: exponents −(M−1),…,M−1 are distinct modulo D/2. In particular that octave recovers P(1)^2. This is the squared quantity governing block drift: the residual centered block sum is P(1)(σ(n)−1/3). The octave distinguishes cancellations in the [bounded versus logarithmic discrepancy classification](https://github.com/eliottcassidy2000/abstract-structures/blob/a02e4be69071b7a5d231f669d2b297b213884898/abstract-concepts/rule150-bounded-versus-logarithmic-center-discrepancy.md), even where octave totals agree.

The balanced example was checked against 131072 direct section samples at every primitive frequency for D=16,32,64,128,256,512 (504 comparisons, largest coefficient error below 0.000017). The formula and cancellation arguments are exact and do not rely on these computations. This is a stationary-center control for an additive rule, not a claim about Rule 30’s nonlinear center or infinite prime gaps.
