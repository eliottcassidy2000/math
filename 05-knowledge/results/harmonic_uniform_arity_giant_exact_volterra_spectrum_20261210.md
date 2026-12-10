# Exact Volterra spectrum for every pure-arity arithmetic giant

December 10, 2026. Extends the [exact binary seam](harmonic_prime_contact_giant_square_root_spectral_threshold_20261210.md) and the ternary giant's small-seam constant. At arity \(r\) the full finite-seam threshold, not just its leading small-seam asymptotic, is the lowest eigenvalue of an explicit \(2(r-1)\)-th order differential problem.

Fix integer \(r\ge2\) and \(C>1\) with \(X/y^r\to C\). Draw uniform \(y\)-rough integers up to \(X\). Keep a sample as a hyperedge only if it is the product of exactly \(r\) distinct primes, all above \(y\). Put labels in \((y,By]\) for fixed \(B>C\), and take \(K\sim c\,y(\log y)^{r-2}\) samples. This is the **pure arity \(r\)** model; for \(r>3\) it is not the unfiltered graph that could receive contributions from fewer prime factors.

Let \(m=r-1\), \(L=\log C\), \(D=d/dx\), and \(P(D)=(D+\tfrac12)(D-\tfrac12)^{m-1}\). Write \(\Lambda_1>0\) for the lowest eigenvalue of
\[
 (-D^2+\tfrac14)^m f=\Lambda f\quad (0<x<L),
 \qquad f^{(j)}(0)=0,\quad (P(D)f)^{(j)}(L)=0
 \quad(0\le j<m).
\]
Then the unique giant of order \(y/\log y\) exists precisely for \(c>c_*(r,C)\), where
\[
 c_*(r,C)=\sqrt C\,\omega(r)(r-2)!\sqrt{\Lambda_1}.
\]
At equality and below, the largest component is \(o_{\Pr}(y/\log y)\). For \(r=2\) this recovers the published trigonometric root. For \(r=3\), the free-end conditions at \(L\) are \(f''-f/4=f'''-f'/4=0\), while \(f=f'=0\) at 0. Thus the finite ternary seam has shifted beam conditions, not only the limiting cantilever approximation.

## 1. Arithmetic to a reflected integral operator

The rough population is \((1+o(1))\,C y^r\omega(r)/\log y\). After Poissonizing the sample count, different unordered \(r\)-sets correspond to distinct integers and have independent occupancies. Eligible \(r\)-sets are exactly those with product of scaled prime labels at most \(C+o(1)\). By the prime number theorem, label scale is \(y/\log y\) with Lebesgue type measure. The probability per eligible hyperedge is asymptotic to \(c/(C\omega(r))\) times \((\log y/y)^{r-1}\). The pair mean operator for the resulting branching process has kernel
\[
 \frac{c}{C\omega(r)(r-2)!}\,
       V_{r-2}(C/(st)),\quad
 V_\ell(z)=\int_{\substack{v_i\ge1\\\prod v_i\le z}}dv_1\cdots dv_\ell,
\]
where \(V_0(z)=\mathbf1_{\{z\ge1\}}\). The factorial counts the unmarked labels as unordered. The hypergraph version of [Bollobás–Janson–Riordan's phase theorem](https://arxiv.org/abs/0807.2040) applies to these bounded kernels with negligible moving boundary, and the active pair kernel on \((1,C)\) is irreducible. The standard monotone coupling between fixed and Poisson sample counts gives the same threshold and critical no-giant conclusion.

Now change variables \(s=e^x,t=e^z\) and conjugate from \(L^2(ds)\) to \(L^2(dx)\) by the factor \(e^{x/2}\). The kernel \(V_{r-2}(C/(st))\) becomes, on \(x+z\le L\),
\[
 e^{(x+z)/2}V_{r-2}(e^{L-x-z}).
\]
Reflect the output at \(L/2\). The operator becomes \(\sqrt C\) times a Volterra convolution \(A\), with convolution kernel \(e^{-v/2}V_{m-1}(e^v)\) for \(v\ge0\). For \(m=1\) this is just \(e^{-v/2}\). For \(m\ge2\), the substitution \(v_i=e^{w_i}\) gives
\[
 e^{-v/2}V_{m-1}(e^v)
 = e^{-v/2}\int_0^v e^t\,t^{m-2}/(m-2)!\,dt.
\]
This is the convolution of \(e^{-v/2}\) with \(e^{v/2}v^{m-2}/(m-2)!\), hence \(A=P(D)^{-1}\) with all initial derivatives of orders \(<m\) zero. Reflection is unitary, so the pair kernel norm before the prefactor is \(\sqrt C\|A\|\).

## 2. Exact spectral readout and the two seam limits

The adjoint of \(P(D)\) with those left-end conditions is \(P(-D)\) with all right-end derivatives of orders \(<m\) zero. This follows by integration by parts: vanishing of those derivatives is sufficient, and necessity follows by testing the free endpoint jets, starting with the leading derivative. Therefore the squared smallest singular value of \(P(D)\) is the displayed lowest eigenvalue of \(P(-D)P(D)=(-D^2+1/4)^m\), with the right-end conditions imposed on \(P(D)f\). The bounded compact inverse \(A\) gives \(\|A\|=1/\sqrt{\Lambda_1}\). Combining with the hypergraph prefactor proves the stated threshold.

On rescaling \([0,L]\) to \([0,1]\) as \(C\downarrow1\), the convolution kernel gives \(A/L^m\to J^m\) in operator norm, where \(Jg(x)=\int_0^x g(z)\,dz\). This is direct kernel convergence after dividing by \(L^m\), since the kernel at \(v\downarrow0\) is \(v^{m-1}/(m-1)!+O(v^m)\). Thus
\[
 c_*(r,C)\sim \frac{\omega(r)(r-2)!}{\|J^{r-1}\|\,(\log C)^{r-1}}.
\]
For \(r=3\), \(\|J^2\|=\beta_1^{-2}\) with \(\cos\beta_1\cosh\beta_1=-1\), the previous turn-on result.

Also, for fixed \(r\ge3\) as \(C\to\infty\), normalize the original \(V_{r-2}\) kernel by \(C(\log C)^{r-3}/(r-3)!\), extending it by zero outside \([1,C]^2\). It tends in Hilbert–Schmidt norm on \([1,\infty)\) to \(1/(st)\): use \(V_{r-2}(z)\sim z(\log z)^{r-3}/(r-3)!\) and the integrable squared majorant \(\mathrm{const}/(s^2t^2)\). The rank-one limit has norm 1, giving
\[
 c_*(r,C)\sim \frac{\omega(r)(r-2)!(r-3)!}{(\log C)^{r-3}}.
\]
These are limiting statements about the fixed-\(C\) formula, not uniform claims when the seam moves with \(y\).
