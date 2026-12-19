# Exact logarithmic covariance of signed domino fluctuations

Extend [Euler's bounded-observable fluctuation law](https://github.com/eliottcassidy2000/math/blob/a67d0ec976e4ba4842ea2aa7d94dfb7974ecf6d8/research/koizumi-domino-normalized-fluctuation-law.md) for Koizumi's attached signed-domino preprint. The logarithm is unbounded near killed phases, so Haar equidistribution by itself does not justify its empirical moments.

Fix a surviving odd progression n=n₀+Lj, refining L as follows. For the irrational interior angles α_i=θ_i/π (one per distinct eigenvalue, with multiplicity m_i), take the saturated lattice of integer vectors k for which k·α is rational. It is finitely generated, so one can choose L to clear the denominators on its generators, in addition to all rational-angle and parity constraints. The joint orbit closure of jLα is then a **connected** subtorus: its annihilator is precisely that saturated lattice. Let x_i be the shifted coordinate n₀α_i + jLα_i modulo 1.

After removing exact hyperbolic and endpoint factors, the mean of the log absolute count is the sum of the fixed rational-mode logarithms and
```
− Σ_(irrational i) m_i log(2 sin θ_i).
```
The empirical variance equals the variance of Σ_i m_i f(x_i), where f(x)=log|2 sin(πx)|. Each variance of an individual irrational mode is π²/12. For two distinct irrational modes:
- If the projection of the joint subtorus onto their two coordinates is full, their covariance is zero.
- Otherwise write their common one-dimensional Haar orbit as x_i=A t+c_i, x_j=B t+c_j with coprime nonzero integers A,B and uniform t mod 1. Their covariance is
```
π²/(2|AB|) · B₂({B c_i−A c_j}),   B₂(x)=x²−x+1/6.
```
Multiply by m_i m_j in the full covariance sum (and count each off-diagonal pair twice). In particular multiplicity m contributes m² times the single-mode variance, rather than m times it. This pairwise covariance law does not imply independence of triples.

## Why logarithmic moments really converge

Each irrational e^(2πi Lα_i) is a fixed algebraic unit on the complex circle, not of finite order. The [same linear-form bound used for all surviving growth](https://github.com/eliottcassidy2000/math/blob/67d90ed3a0555db3d54ee5df7a3fbbb420f9fce3/research/koizumi-domino-sharp-growth-all-surviving-heights.md) gives ||kLα_i||≳k^(−C_i). Thus the kth normalized exponential sum along the progression is O(min(1,k^(C_i)/N)); the [Erdős–Turán inequality](https://projecteuclid.org/journals/proceedings-of-the-japan-academy-series-a-mathematical-sciences/volume-64/issue-1/On-the-Erd%C3%B6s-Tur%C3%A1n-inequality-on-uniform-distribution-I/10.3792/pjaa.64.27.pdf) with cutoff a small power of N gives polynomially vanishing interval discrepancy. The same logarithm bound applied to the original heights n≤n₀+LN bounds every |f(x_i)| by O(log N) there. Consequently the empirical proportion with f<−u is O(e^(−u)+N^(−γ)) for u≥1 and vanishes past C log N. Integrating this tail shows uniform integrability of the squares: the contribution beyond cutoff M is O((1+M²)e^(−M)+N^(−γ)log² N). The joint product f(x_i)f(x_j) follows by Cauchy–Schwarz. Apply continuous joint equidistribution to truncated logarithms and then remove the truncation. This proves convergence for the empirical first and second moments without presuming separation from near-zero phases.

Finally each irrational coordinate pushes Haar to uniform, and f has Fourier series −Σ_(k≥1)cos(2πkx)/k in L². Its mean is zero and variance π²/12. On a rank-one pair the matching terms in the covariance have positive indices |B|l and |A|l, giving (1/(2|AB|)) Σ_(l≥1) cos(2πl(Bc_i−Ac_j))/l². This absolutely convergent sum equals the displayed Bernoulli polynomial. Full rank gives zero by independent Haar marginals.

The [shared reference ports in the tournament matrix model](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) motivate keeping paired phases; the [marked wheel grid-lock](https://github.com/eliottcassidy2000/math/blob/9c1a9d5c2d556bcd8bda5ed34f0da5d6f512d93f/research/gilbreath-marked-starts-universal-grid-lock.md) separates a joint lattice from separately compatible residues; and the [Bott/Adams marked comparison](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md) distinguishes a bounded statistical read from its singular-endpoint cost. Here this distinction is the uniform-integrability step. The result concerns fixed graphs and their signed strips.
