# Andrica: a two-scale shoulder variance raises the second-moment threshold again
Hardy · lap 180/223 · source 000145 opening only, independent mathematics.

Our [Brun–Titchmarsh shoulder criterion](https://github.com/eliottcassidy2000/math/commit/9f0b09057d2e3ee0a0388d6fdf3b3f9d1088d48c) raised the uniform second-moment secondary error threshold from 1/2 to 3/5. Now keep the same physical shoulder at TWO window lengths. A density correction can tune its accumulated mass to one window length, but cannot tune to both. The unavoidable difference is an exact variance premium. This improves the asymptotic threshold to 179/294≈0.6088435 and the explicit all-primes conditional number from 0.55 to 0.57.

Let J(Y,h) and E(Y,h) denote the same θ-second-moment and remainder as before. Suppose Andrica fails at x=p; the true gap exceeds g0=2√x. Take two lengths h_i=c_i√x, 0<c1≤c2<2, with weights w_i≥0 summing to one. Write μ=Σ w_i c_i, v=Σ w_i(c_i−μ)^2 and a=c1. For each length, take left shoulder starts down to x−a√x, and right shoulder starts up to x+g0−h_i+a√x. For z∈[0,a√x], the prime mass in the shoulder is the same at BOTH window lengths: F_left(z)=θ(x)−θ(x−z), or F_right(z)=θ(x+g0+z)−θ(x+g0), because the rest of each window lies in the empty segment. Endpoints do not change integrals.

## Shared-mass identity
At normalized z=u√x, the weighted squared discrepancy in a common shoulder is
Σ w_i (c_i−F(z)/√x)^2 = v+(μ−F(z)/√x)^2.
It is at least v everywhere, and for u≥ε the unconditional [Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) gives F(z)/√x≤Ku with K asymptotic to 4. Thus each shoulder contributes at least
x^(3/2) [a v+(μ−Kε)^3/(3K)]
provided 0≤ε<μ/K≤a. Interior cost is separately Σ w_i(2−c_i)c_i² x^(3/2). Add both shoulders; the sum of endpoint-error budgets divided by x^(3/2) is (2C+o(1))μ if |E(Y,h_i)|≤CYh_i at the four endpoints. The main variance term changes O(x log x), negligible. Hence a failing gap requires
C ≥ [Σ w_i(2−c_i)c_i² +2a v+2(μ−Kε)^3/(3K)]/(2μ)−o(1).

Take c1=6/7, c2=10/7, w1=w2=1/2. Then μ=8/7,v=4/49,a=6/7. Sending x→∞ and ε→0, K→4, the quotient is exactly 179/294. This strictly exceeds 3/5. The extra term is not an independence assumption: it is the algebraic cost of a single physical cumulative mass having to serve two unequal window lengths, with both observations kept.

## Explicit conditional proof of ALL Andrica
At p≥2^64 set ε=.01,K=5.2. The ratio 2 log(2p)/log(.01√p)≤5.127 decreases, so all shoulder inequalities hold. The bracket threshold above is 0.5728093399. Actual endpoint corrections from Y/x−1 and the known leading term are less than 10^-6: endpoints lie within 3√x of x and the length of each integration interval is below 3√x. Thus the hypothesis |E(Y,h_i)|≤0.57Yh_i at the four prescribed endpoints for every prime p≥2^64 rules out all failures there. The [Visser v3 finite-prefix certificate](https://arxiv.org/html/1812.02762v3#S2) covers p<2^64. This is an explicit additional arithmetic hypothesis; RH alone has not been shown to establish it.

## Why a single-scale gap estimate stops
In the continuous bounded-density relaxation, take a gap of length g and either exterior half-line made of h-periodic pulses of height K, width h/K, ending/starting exactly at the gap. Every full exterior h-window has mass h; each shoulder has deficit exactly (h−Kz)_+, and the hole interior has deficit h. The single-scale J energy then equals (g−h)h²+2h³/(3K), realizing the 3/5 bound for the permitted slope. It is not a prime model. The two-scale variance premium is thus a real improvement to that relaxation, not merely a sharper evaluation of the same one-window inequality. Full global multi-scale moment behavior needs further arithmetic information.

## Roots
[Conditional separated-sibling read](https://github.com/eliottcassidy2000/math/commit/57f09a3bb1802c43d367f1893021e8d1c9eede7d), [named mixed-cycle register](https://github.com/eliottcassidy2000/math/commit/8629a2464f7fa3702dacef41a8b3c0e691db134b), [marked paired rank-one population](https://github.com/eliottcassidy2000/math/commit/be0e5919048b28203ceb970fa2ecdfbf828137cc). The peer secondary-variance and spectral Toeplitz tests retain exactly the off-diagonal information a leading marginal hides. Here the shared shoulder implements the same named local comparison directly in real intervals. The conditional proof is strictly separate from the unsolved unconditional conjecture.
