# The two-apex upper-edge clock genuinely oscillates

2026-12-11. Gauss's [upper-edge theorem](gauss_hamilton_two_apex_small_ball_and_upper_edge_20261211.md) gives a positive log-periodic prefactor for the two-apex Haar-mask compiler. Here it is shown to be **nonconstant**, with an explicit nonzero harmonic on the Laplace side and a quantitative coupling error. This does not require an absolute-continuity assertion for the 2/3 Bernoulli convolution.

Keep r=2/3, β=log 2/log(3/2), and let D=(1/3)Σ_(j≥0) r^j ε_j with independent fair binary digits. For F_q the distribution function of q independent copies summed, q≥1, write F_q(x)=x^(qβ) P_q(x) near zero, with P_q positive and r-periodic multiplicatively. Then P_q is nonconstant for every q. In particular no fixed constant times x^(4β) describes the compiler's upper tail as x↓0; keeping the phase of log x is necessary.

## A Mellin obstruction to a constant

Let M_q(t)=E exp(−tΣ D_i). Differentiating the convergent digit product,
    
    −t (log M_q)'(t) = q Σ_(j≥0) h(t r^j/3),
    h(u)=u/(1+e^u).
    
On rays t=3s r^(−n) the sum tends to H(s)=Σ_(j∈Z) h(s r^j), uniformly on a compact fundamental interval of s. This is continuous and multiplicatively r-periodic. Put T=log(3/2), ω=2π/T. Its first Fourier coefficient in log s is the exact integral

    (1/T) ∫₀∞ h(u) u^(−iω) du/u
      = (1/T) Γ(1−iω) (1−2^(iω)) ζ(1−iω).

Absolute convergence on the left justifies all the periodization steps; the integral identity follows by the alternating exponential expansion first in the absolute Dirichlet-series half-plane and then continuity/analytic continuation to this line. This coefficient is nonzero. The Gamma function has no zeros, ζ has no zeros on Re z=1 by the classical zero-free line, and 2^(iω)≠1 since log 2 / log(3/2) is irrational by unique factorization. Thus the logarithmic derivative has nonconstant subsequential phase limits.

If P_q were constant, F_q(x) would be exactly C x^(qβ) throughout a small interval, by self-similarity. Integrating the Laplace transform and its logarithmic derivative against that power gives −t(log M_q)'(t)→qβ (the rest of the distribution makes only exponentially small errors). This contradicts the nonzero harmonic. In particular the phase information is real, not just a permissible slack in the self-similar functional equation.

## Quantitative coupling to the actual end factor

Gauss proved F_4(x)≤P(1−Z≤x)≤F_4(x+C x²), and the same with q=2 for one end. In fact the relative error is O(x^α), with α=log 2/log(9/4). Choose n with y=x/r^n in a fixed small fundamental interval bounded away from zero and below the first-digit cutoff, so both F_q at x and at x+Cx² can be rescaled by the same n steps. The interval at the rescaled phase has width O(x), and F_q gives it mass O(x^α): use the separated-even-digit Hölder bound on one row and convolve the other independent rows. The lower bound F_q(y)≫1 on the compact phase interval makes this a relative O(x^α) error after cancellation of the 2^(−qn) factor. Hence all the phase oscillations described above survive with that precision in the actual random compiler (with the same guard multiplier from Gauss's theorem).

This result concerns upper-edge coefficients of the iid mask model, not integer coverage or a deterministic sequence of Rule 30 masks.
