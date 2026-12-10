# At fixed address dimension, Artin Smith lengths follow the classical carries chain

December 10, 2026. The [small carry transfer](affine_smith_small_carry_transfer_with_residue_register_20261210.md) identifies a different limit from the large-\(d\) Gaussian circuit. Keep the base \(p\), address dimension \(d\), mark rank \(r\), and subfield exponent \(s\) fixed, and let the extension degree \(t\to\infty\) through multiples of \(s\). Then the full Smith valuation has a linear mean and Gaussian fluctuations; each nonzero subfield residue has the same limiting law and, in fact, the residue-conditioned histograms become exponentially close.

Put \(m=p^s-1>1\), and set \(f(c)=\max(0,d-r-c)\) for carries \(c=0,\ldots,d-1\). In the small transfer, setting its residue label to 1 and dividing each entry by \(p^d\) produces
\[
P(c,c')=\Pr\left(\left\lfloor\frac{S+c}{p}\right\rfloor=c'\right),
\qquad S=\text{sum of \(d\) independent uniform base-\(p\) digits}.
\]
This is exactly the [Holte carries chain, studied by Diaconis and Fulman](https://arxiv.org/abs/0902.0179), not just an approximation to it. The Smith valuation \(E_t\) is the additive statistic \(\sum_i f(c_i)\) on a closed path, with the subfield residue condition.

If \(\lambda(w)\) is the positive maximal eigenvalue of \(P\operatorname{diag}(e^{wf})\), then for each fixed real \(w\) and each nonzero subfield residue,
\[
 \mathbb E[e^{wE_t}\mid\text{that residue}]
     =\lambda(w)^t(1+O_w(\kappa_w^t)),\qquad \kappa_w<1.
\]
In particular the limiting pressure is \(\log\lambda(w)\), and near \(w=0\) the estimate also holds in a complex neighborhood with a uniform exponential error. Hence
\[
  \frac{E_t-t\mu}{\sqrt t}\ \Rightarrow\ N(0,\sigma^2),\qquad
  \mu=(\log\lambda)'(0),\quad \sigma^2=(\log\lambda)''(0).
\]
For \(r<d\) the variance is positive. For **rank one** (\(d\ge2\)) the constants are particularly simple:
\[
 \mu=\frac{d-1}{2},\qquad
 \sigma^2=\frac{d+1}{12}\frac{p+1}{p-1}.
\]
Thus the 27-address motif \(p=3,d=3,r=1\), stretched through longer ternary extensions with fixed subfield, gives mean \(t\) and variance asymptotic to \(2t/3\). This is the fixed-\(d\) opposite of the prior \(\sqrt d\)-scale results.

## Why the residue sector decouples

For a Fourier character \(\xi\) of \(\mathbb Z/m\), specialize \(y=\xi\) in the small transfer at digit \(i\) and put \(z=e^w\). The \(\xi=1\) matrices are all \(p^dP\operatorname{diag}(e^{wf})\). In every nontrivial Fourier sector, the normalized matrix is dominated entrywise in absolute value by \(P\operatorname{diag}(e^{(\Re w)f})\), with a strict deficit in entry \((0,0)\): the raw sums 0 and 1 both occur with positive weight in that entry, and their output phases are different since \(p^i\) is a unit modulo \(m\). There are just \(s\) phases of the digit index. For fixed real \(w\), a common strictly smaller nonnegative matrix dominates every twisted factor and has strictly lower Perron radius. The reason is that the untwisted chain is irreducible: repeatedly using raw sum zero reaches carry zero; from zero a sufficiently long block can reach every carry by choosing the sum of \(d\) integers in the corresponding interval of length a power of \(p\). All states have self-loops (use raw sum \((p-1)c\)), so the top eigenvalue is simple and strictly dominant.

Fourier inversion gives the contribution \(\lambda(w)^t/m\) to each residue from the untwisted factor and exponentially smaller twisted terms, uniformly among the fixed residues. Divide by the same estimate at \(w=0\). The nonzero-residue coefficient is an exact arithmetic count by the small-transfer bijection, so this inference does not use the possibly ambiguous all-zero/all-max output words in the invariant residue. Analytic perturbation of the simple Perron eigenvalue gives the complex-neighborhood assertion and then the normal limit by expanding \(\log\lambda\) at \(w=O(t^{-1/2})\).

In fact on \(|z|=1\) the same \((0,0)\) deficit bounds all twisted generating polynomials by \(O(\kappa^t)\) uniformly. Coefficient extraction and the fact there are at most \(t(d-r)+1\) coefficients yield exponentially small total variation distance between the normalized valuation histograms of any two nonzero residues. Thus the residue register can be retained exactly at finite \(t\), but its choice does not influence this large-\(t\) law.

## The rank-one constants

The stationary carry has the law of \(\lfloor U_1+\cdots+U_d\rfloor\) for independent uniform variables on \([0,1]\). Indeed splitting each \(U_i\) into its first base-\(p\) digit and independent uniform remainder realizes the same recursion \(\lfloor(S+c)/p\rfloor\). This is the Eulerian distribution. Symmetry gives mean \((d-1)/2\). For \(d\ge2\) the fractional part of the sum is uniform and independent of each individual \(U_i\), by adding at least one other independent uniform modulo one. Thus the variance of the floor is \(d/12+1/12\). Also \(S+c\bmod p\) is uniform conditional on \(c\), since \(S\) includes a uniform digit, so
\[
\mathbb E[C_{\rm next}-(d-1)/2\mid C=c]=\frac{c-(d-1)/2}{p}.
\]
Stationary covariance at lag \(j\) is therefore \(p^{-j}(d+1)/12\). In rank one \(f(c)=d-1-c\); summing these covariances gives the displayed variance. For general rank the variance is the usual additive-chain covariance sum (equivalently the pressure derivative). It can vanish only for a coboundary plus a constant on the allowed transitions, by solving the finite Poisson equation and taking the martingale variance. Since every state has a self-loop, that would force \(f\) constant across states, which is excluded by \(r<d\).
