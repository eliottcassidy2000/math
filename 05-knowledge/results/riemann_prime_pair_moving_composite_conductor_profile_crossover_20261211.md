# Moving composite conductors retain a full prime profile in the centered pair model

2026-12-11. Extend the [fixed-conductor centered singular-series calculation](https://github.com/eliottcassidy2000/math/commit/aed46d3e1249f052ae4eb41560ba4e7b2e65780a) to arbitrary moving conductors. This is a singular-series model, not an asymptotic for the signed error on actual primes.

Let q≥2 be any integer, Q=q/gcd(q,2), λ=Q/H, and B(q) the set of odd primes dividing q. For any set B of odd primes put

    C_B = ∏_(p>2, p∉B) (1−1/(p−1)^2),
    A_B(r) = ∏_(p|r, p>2, p∉B) (p−1)/(p−2),
    F_B(λ) = 2 C_B Σ_(r≥1)(1−2λr)_+ A_B(r) − 1/(2λ).

Then uniformly in q and H with λ in a fixed compact subset of (0,∞),

    [φ(q)/Q] Σ_(h≥1) (1−h/H)_+ S(h) [1_(q|h)−1/φ(q)]
      = F_{B(q)}(λ) + O(log(2H)/Q),

where S is the twin-prime singular series. In particular, a moving conductor is not described solely by its scale ratio: even after this normalization its eventual prime markings determine the crossover.

## Formula and uniformity

The positive shifts are exactly 2Qr. Using the even-shift Euler product and φ(q)/Q=∏_(p∈B)(1−1/p), their normalized singular series is exactly 2C_B A_B(r); the marked primes' multiplier cancels their factors in the twin-prime constant. The negative term is −1/Q times the uncentered triangular sum, which is H/2+O(log(2H)), independently of the conductor.

For the last estimate write S(2r)=2C_∅ Σ_(d|r) a(d), where a(d)=∏_(p|d)1/(p−2) for odd squarefree d and zero otherwise. The triangular lattice sum at spacing 2d is H/(4d)+O(1) for d≤H, and zero for d>H. The product identity C_∅ Σ_d a(d)/d=1 supplies the main term. For the uniform error, a(d) is bounded above by d^−1 Σ_(k|d) g(k), with g(k)=∏_(p|k)2/(p−2) on odd squarefree k. Since Σ_k g(k)/k converges, the a(d) mass on each dyadic interval is O(1), and both the sum below H and the omitted main-term tail have the asserted bounds.

## Inclusion monotonicity and the extremal envelope

For every decreasing nonnegative finitely supported weight w(r), the positive mass 2C_B Σ_r w(r) A_B(r) is nondecreasing as B grows. For a single new prime p∉B, put A'=A_(B∪{p}); then A_B(r)=A'(r)(1+1_(p|r)/(p−2)) and A'(pr)=A'(r). Adding p changes that mass by

    [2 C_B/(p−2)] [ (1/p) Σ_r A'(r) w(r) − Σ_r A'(r) w(pr) ].

Expand A' into its nonnegative divisor sum. For each divisor d separately, Σ_j w(pdj)≤(1/p)Σ_j w(dj) by taking the last member of each block of p. For the triangular kernel the inequality is strict whenever 0<λ<1/2: the d=1 block already has a strict decrease. Passing to more primes by convergence proves that the pointwise lowest crossover is the unmarked profile, and the highest one has all odd primes marked. In the fully marked case the upper envelope simplifies exactly to

    −1 + {t}(1−{t})/t,   t=1/(2λ),

obtained by summing the untwisted triangle. At λ≥1/2 the curves coincide, since no positive shift fits in the window. The monotonicity concerns the normalized model and should not be read as monotonicity for actual prime pairs.

## Recover each marking from two kinks

The upward derivative jump J_r at λ=1/(2r) is 4r C_B A_B(r). In particular for any odd prime p,

    J_p / (p J_1) = 1       if p∈B,
                    (p−1)/(p−2) otherwise.

Thus the full profile is recoverable, not merely its singular constant. Profile convergence on each fixed prime implies locally uniform convergence of the whole crossover, since only finitely many r contribute on each compact λ interval and the product tail is absolutely summable. Conversely the profile is determined by the limiting function through the kinks (or finite differences inside the two adjacent affine pieces after adding 1/(2λ)). Every prime profile occurs along a sequence of ordinary composite conductors: take Q_j=2^j times the product of primes in B up to j, q_j=2Q_j, and H_j≈Q_j/λ. More explicitly, if two profiles agree up to R and λ stays above 1/(2R), the finite residual factors agree and the only difference is the Euler-product tail, uniformly O(1/R) for λ in any compact subset of that range. The collection of limiting curves is therefore a faithful encoding of which prime slots were marked, with large-prime differences visible only at small-ratio kinks or through the product tail.

This is a marked-conductor dictionary entry: the derivative jumps play the role of a separating observation, whereas a fixed-conductor asymptotic mixes the individual pair densities.
