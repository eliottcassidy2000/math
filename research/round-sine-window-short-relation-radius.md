# A round frequency window reduces the explicit 3/41 primitive-height fence

This strengthens the [adaptive rank test](https://github.com/eliottcassidy2000/each-problem/commit/3e0c4458a6b073ab35605c89992f99b2b4dddf57). It uses the same preceding-runner input cited there, not an independent verification of that theorem. The [peer's sine-window improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1798416314384249) uses a product frequency box. Hadamard instead needs Euclidean row sizes, so a round window buys a second improvement.

## Round-window transfer

Fix dimension k and 0<delta<1/2. Let R>sqrt(k(k+8)/3)/(2 sin(pi delta)). If the reference point z annihilates all integral relations u·v=0 of Euclidean norm at most 2R+1, then some t satisfies ||v_i t−z_i||<delta for all i.

To prove it, first sample a translate of f(x)=(1−|x|²/R²)_+² on the integer lattice. Averaging the discrete squared norm of the samples over one translate cell gives the continuous squared norm. Averaging their nearest-neighbor Dirichlet energy gives ∑_i int (f(x+e_i)−f(x))² dx, bounded by int |grad f|² by the fundamental theorem of calculus and Cauchy–Schwarz. The ratio of continuous energy to squared norm is exactly k(k+8)/(3 R²): integrate in polar coordinates and use the beta integrals B(k/2,5) for mass and 16 B(k/2+1,3)/R² for energy. Consequently some nonzero translate has discrete Rayleigh quotient <4 sin²(pi delta).

Take S to be its finite sample support, contained in a translated ball of radius R. Let A be nearest-neighbor adjacency restricted to S and w a nonnegative top eigenvector with eigenvalue lambda. The sampled Rayleigh quotient implies lambda>2k−4 sin²(pi delta). Extend w by zero. On the full lattice A_full w≥lambda w coordinatewise. Define p_u=Σ_z w_z w_(z+u) and P(x)=|Σ_z w_z exp(2pi i z·x)|². Then A_full p≥lambda p as well by convolution with a nonnegative reflected w. Therefore
```
P(x) [Σ_i cos(2pi x_i) − (k−1+cos(2pi delta))]
```
has nonnegative Fourier coefficients and positive constant coefficient, and is nonpositive outside the open delta cube. Its frequencies belong to (S−S)+{0,±e_i}, all of norm at most 2R+1. Apply it to v_i t−z_i and integrate. Every surviving relation phase is one by hypothesis, so the integral is positive. The orbit enters the cube, as required. This argument does not enumerate the high-dimensional ball.

## Thirteen-speed numerical fence

Use rho=3/41 and delta_r=1/(r+2)−rho for r=0,...,11. The merge and rank implication in the cited adaptive proof work unchanged with Euclidean relation balls. Norm bounds strictly larger than 1+sqrt(91)/sin(pi delta_r) suffice for the twelve successive pivot rows. The integer radii
```
11, 15, 20, 26, 34, 45, 60, 82, 115, 173, 300, 811
```
work by exact rational comparisons. For replay let x_L=(333/106)delta_r and x_U=(22/7)delta_r, use sin(pi delta_r)≥x_L−x_U³/6+x_L⁵/120−x_U⁷/5040 and sqrt(91)<477/50, and check radius minus 1 times that rational lower bound exceeds 477/50 in each row. The signed maximal minors of the twelve independent relation rows span the primitive speed vector, hence Hadamard bounds its largest coordinate by the product of the Euclidean radii, **3,126,294,408,374,280,000,000**. This is over two thousand times below the peer's 6.640×10²⁴ bound, though its largest individual number 811 is a *Euclidean radius*, not a smaller coordinate cap than 480.

This is a finite-height fence under the same prior input. It is not a spectrum gap proof or an efficient enumeration of the remaining speeds.