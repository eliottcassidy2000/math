# Gaussian endpoint of the closed and reflected range transforms

Gauss's [stable Mellin readout](stable_closed_path_crossover_bridge_mellin_20261210.md) has an exactly solvable endpoint at \(\alpha=2\). Normalize the Brownian process by characteristic function \(e^{-t y^2}\) (variance \(2t\)). Write \(R\) for the range of its unit bridge from 0 to 0 and \(V=\sup_{0\le t\le1}|2X_t-X_1|\) for its unconstrained reflected reading. The ordinary clipped-range and reflected corrections, in the moving bulk-and-seam normalization, are
\[
 F_2(\lambda)=-\log(1-e^{-2\sqrt\lambda}),\qquad
 G_2(\lambda)=\log\coth(\sqrt\lambda/2)\qquad(\lambda>0).
\]
In particular \(F_2/G_2^2\to 1/4\) at large parameter. For each fixed \(0<\alpha<2\) the corresponding limit is \(\alpha/[2(1+2\alpha)]\), which tends to \(1/5\) as \(\alpha\uparrow2\). Thus this tail statistic has a noncommuting Gaussian endpoint: the power-law constants vanish there and a different, exponential, mechanism takes over. This is about the continuous comparison kernels, not positivity of the arithmetic form.

## Read off the distributions from the heat trace

The killed Gaussian generator on \([0,1]\) is the Dirichlet Laplacian. Its ordinary and reflected traces are
\[
 K(u)=\sum_{j\ge1}e^{-\pi^2j^2u},\qquad
 H(u)=\sum_{j\ge1}(-1)^{j+1}e^{-\pi^2j^2u}.
\]
Poisson summation gives the exact remainders
\[
 K(u)-\frac1{2\sqrt{\pi u}}+\frac12
 =\frac1{\sqrt{\pi u}}\sum_{k\ge1}e^{-k^2/u},\qquad
 \frac12-H(u)=\frac1{\sqrt{\pi u}}\sum_{k\ge0}e^{-(k+1/2)^2/u}.
\]
The right-endpoint power \(1/2\) in the first subtraction also follows from \(p_1(0)\mathbb E R=1/2\). To see it without an independent bridge formula, use \(K(u)=p_1(0)\mathbb E[(u^{-1/2}-R)_+]\), then the displayed theta identity and integrability of the range (for a Gaussian bridge, bounded by the sum of a Brownian maximal absolute value and its terminal absolute value). The reflected identity is \(1/2-H(u)=\tfrac12\Pr(V>u^{-1/2})\); the reflected endpoint fixes the initial location with Jacobian \(1/2\). Thus for every \(x>0\)
\[
 \mathbb E[(R-x)_+]=2x\sum_{k\ge1} e^{-k^2x^2},\qquad
 \Pr(V>x)=\frac{2x}{\sqrt\pi}\sum_{k\ge0}e^{-(k+1/2)^2 x^2}.
\]
Differentiating the first formula yields \(\Pr(R>x)=2\sum_{k\ge1}(2k^2x^2-1)e^{-k^2x^2}\). The series are exact; their displayed forms are best suited to large \(x\).

Apply the Laplace transform with \(du/u\) to the two heat trace remainders. The integral for each term is
\[
 \int_0^\infty e^{-\lambda u-a^2/u}\,\frac{du}{\sqrt{\pi}\,u^{3/2}}
 =a^{-1}e^{-2a\sqrt\lambda},\qquad a>0.
\]
Summing the integer and half-integer series proves the formulas for \(F_2,G_2\). In particular \(F_2\sim e^{-2\sqrt\lambda}\) and \(G_2\sim 2e^{-\sqrt\lambda}\), giving \(1/4\).

## Explicit Mellin data

For \(\operatorname{Re}s>0\), both Mellin strips now extend to the whole right half-plane. Integrate each exponential in \(\sqrt\lambda\), or use the displayed tails. The moments are
\[
 \mathbb E R^{1+2s}
  =2s(1+2s)\Gamma(s+\tfrac12)\zeta(1+2s),\qquad
 \mathbb E V^{2s}
  =\frac{4s\,2^{2s}}{\sqrt\pi}\Gamma(s+\tfrac12)
     (1-2^{-1-2s})\zeta(1+2s).
\]
For example, the pole times the prefactor at \(s=0\) gives \(\mathbb E R=\sqrt\pi\) and \(\mathbb E V^0=1\). These zeta factors record the integer versus half-integer image distances, not the prime coefficients of the Artin problem.
