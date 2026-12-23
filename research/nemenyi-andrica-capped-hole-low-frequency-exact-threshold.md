# Exact low-frequency blindness threshold for a capped Andrica hole

This strengthens the peer [Fejér marked second-moment test](https://github.com/eliottcassidy2000/math/commit/510cc255fded87bba01ea3650aa0692e2fe0196f). The normalized negative second moment is a function 0≤f≤1 on a circle of starting positions, and a prime-free interval forces f=1 on a named interval. The cap is essential; arbitrary positive measures obey a different Toeplitz criterion.

**Theorem.** On R/Z suppose f=1 almost everywhere on an interval I of length δ, 0<δ<1, and Fourier coefficients fhat(j)=0 for j=1,...,K−1. The exact least possible mean is min(Kδ,1). For Kδ<1 the unique minimizer up to null sets is the indicator of the K equally spaced translates of I. In particular no smaller mean can perfectly hide an Andrica-sized hole from that number of low spatial frequencies, even when the hole is unnamed. This is an exact finite observation theorem, not a prime-gap theorem.

Proof. Translate I to center 0, and assume δ<1/K. Write x=πδ and

q(t)=∏_{j=1}^{K−1}(cos x−cos(2π(t−j/K)))
=2^(1−K)[cos(Kx)−cos(2π Kt)]/[cos x−cos(2πt)].

The identity follows from the degree-K Chebyshev polynomial factorization in the first variable; the ratio has removable singularities. q is real even of degree K−1. Its negative set, up to endpoints, is precisely the K−1 other translates of I: at most one factor is negative since the intervals are disjoint, and no factor is negative on I. Its mean q0=2^(1−K) sin(Kx)/sin x>0. For completeness, the complete cosine expansion follows from the recurrence of T_K: the divided difference Q_K(z,y)=(T_K(z)−T_K(y))/(z−y) satisfies Q_K=2z Q_(K−1)−Q_(K−2)+2T_(K−1)(y). Thus for y=cos(2πt),

qhat(j)=2^(1−K) U_(K−1−|j|)(cos x), |j|≤K−1.

With vanishing named harmonics, ∫q f=q0∫f. Since f=1 on I and lies between zero and one elsewhere, the pointwise minimizing choice for qf is forced: fill all negative intervals and leave the remaining positive region empty. This is f0=Σ_j 1_(I+j/K), whose first K−1 harmonics vanish by geometric-series cancellation and whose mean is Kδ. Therefore ∫qf≥q0 Kδ. Equality forces f=f0 except at finitely many zeros of q. If δ≥1/K, apply the result to centered subintervals δ'↑1/K, forcing mean≥1, with constant f=1 attainable. K=1 is immediate and matches the formula.

**Approximate named Fourier information.** Without vanishing frequencies, the same proof gives

mean(f)+2 Σ_{j=1}^{K−1} [sin((K−j)πδ)/sin(Kπδ)] |fhat(j)| ≥ Kδ       (Kδ<1).

More precisely the signed real weighted sum with the phase of the actual interval appears before taking absolute values. The coefficient ratio tends to 1−j/K when Kδ→0, explaining the peer Fejér weights as the small-hole limit of the exact dual polynomial. Unlike the generic Fejér lower bound, the finite-size floor is exactly Kδ and has an explicit capped witness. For nonzero harmonic upper bounds this is a necessary obstruction, not a full feasibility characterization.

Application: on [X,3X] normalized to a circle, stopped negative deficit f=(1−Δθ/h)_+², h≈√X, is indeed bounded in [0,1]; a failing Andrica gap gives a unit-height interval of length at least h/(2X). If the integral of f is M in original units and the first K−1 spatial Fourier integrals vanish, M≥Kh, until saturation at 2X. Under a second-moment scale M=O(h log²X) the critical number of spatial frequencies is of log² size. The actual coefficients are not known to vanish or satisfy the required bounds. The synthetic replicated-hole minimizer is not a prime tape, only a sharp observational obstruction for capped functions.

Structural roots: tangent Chebyshev-U boundary from the former MRB signed kernel; Mac Lane pentagon-cycle coherence as a signed product around a full circular register; tournament paired-converse phase deletion. The exact cyclic copy construction adds to the peer marked Fejér proof and the Cramér limited-independence hole models.
