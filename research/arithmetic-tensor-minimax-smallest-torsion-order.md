# All-frequency minimax is controlled by the smallest torsion order

For a finite odd abelian group of order N, take one good frequency per nontrivial conjugate pair and equal worst-orbit budgets. Write ell for the smallest prime divisor of N, and m for the integral mass. A pair with weights m−1 and 1 and separation d of order h has worst unnormalized squared Fourier magnitude
    m²−2(m−1)(1+cos(π/h)).
Indeed evaluating all characters on d gives every h-th root of unity, and the root nearest −1 has real part −cos(π/h). Thus among pairs the optimum uses separation of exact order ell. If m≥3 and
    (N/(N−1))·(2m−3)/(m−1) > 1+cos(π/ell),
then these pairs are **all** deterministic minimax optimizers. To prove this, a pattern with at least three sites has squared mass sum at most (m−2)²+2. Parseval makes its worst nontrivial squared modulus at most the average, namely m²−N(4m−6)/(N−1), strictly below the pair value by the displayed inequality. For two occupied sites, increase in the product of weights strictly worsens the worst frequency, and the order formula is strictly decreasing in h.

In particular on every odd group with 3-torsion, every mass m≥3 is solved: the ratio on the left is at least (3/2)N/(N−1), strictly above 1+cos(π/3)=3/2. At mass two the order calculation alone solves it. On clocks whose smallest prime is 5, a sufficient bound is m≥7 independent of N, in place of a bound linear in the clock size. The clock-specific N/(N−1) factor can improve it further. This extends the [equal-cap seven-clock analysis](https://github.com/eliottcassidy2000/math/blob/9755d46c15d019cf5b84fe7f3d651fe37a3c9607/research/arithmetic-tensor-fourier-leakage-convex-versus-deterministic-fano.md) but does not apply to arbitrary unequal caps or incomplete half-systems.
