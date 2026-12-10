# A finite Pick harmonic budget limits to a literal Weil prime window

The [Pick harmonic-budget theorem](artin_pick_harmonic_budget_transition_all_singularities_20261210.md) has a limiting form. Move a whole block to the right while keeping its reciprocal budget \(H\to h\). The projected witness becomes an ordinary **time cutoff of length \(2h\)**, and its Gram tends to a Weil autocorrelation form involving only prime powers \(p^b\le e^{2h}\). So a fixed budget is a literal prime window, not just an effective number of rows. The form is the [standard compact-support Weil mechanism](https://websites.umich.edu/lagarias/doc/bombieri.pdf), obtained here as a limit of finite Euler-domain comparisons.

Fix a nontrivial Artin representation, with completed derivative \(D_\Lambda=D_\infty+D_{\rm Euler}\), using conductor and Gamma factors in \(D_\infty\). Suppose the centered real nodes \(x_{P,j}\) satisfy \(\min_j x_{P,j}\to\infty\) and \(\sum_j1/x_{P,j}\to h\in(0,\infty)\). Let
\[
 g(t)=\sum_i c_i e^{-a_i t},\qquad a_i>1/2,\qquad
 F(t)=\mathbf1_{[0,2h]}(t)g(t),\qquad
 \widehat F(y)=\int_0^{2h}F(t)e^{-iyt}\,dt .
\]
The limiting form on this witness is exactly
\[
\begin{split}
 Q_h(F)={}&
 \frac1\pi\int_{\mathbb R}\Re D_\infty(1/2+iy)\,|\widehat F(y)|^2\,dy\\
 &-2\Re\sum_{p^b\le e^{2h}}
 \frac{\log p}{\sqrt{p^b}}\operatorname{tr}(F_p^b\mid V^{I_p})
 \int_0^{2h-\log(p^b)}
             F(t+\log(p^b))\,\overline{F(t)}\,dt .
\end{split}
\]
Use the convention that the Pick matrix is paired linearly in the coefficient indexing its first argument. Ramified primes enter by inertia invariants as usual. A negative value of this finite-prime form forces failure in **every** such moving-block sequence with the prescribed budget \(h\), regardless of the distribution of the nodes inside it.

## Limit of the rational witness

For each block normalize its Blaschke product at zero:
\[
 B_P(z)=\prod_j\frac{x_{P,j}-z}{x_{P,j}+z},\qquad B_P(0)=1.
\]
On compact sets \(\log B_P(z)=-2zH_P+O(|z|^3 H_P/(\min x_{P,j})^2)\), so \(B_P(z)\to e^{-2hz}\). Use the explicit high-block witness
\[
 f_P(z)=\sum_i c_i\frac{1-B_P(a_i)B_P(z)}{z+a_i}.
\]
It is in the high rational span because the putative fixed pole at \(-a_i\) cancels, and its limit is precisely the Laplace transform of \(F\):
\[
 f_P(z)\longrightarrow
 \sum_i c_i\frac{1-e^{-2h(z+a_i)}}{z+a_i}.
\]
Choose \(a\) with \(1/2<a<\min_i a_i\). On the vertical line \(\Re z=-a\) the products \(B_P\) are bounded by \(e^{O_a(H_P)}\) uniformly in height, by the elementary factor bound \((x+a)/(x-a)\). The resulting functions are dominated by \(O((1+|\Im z|)^{-1})\) there and on \(\Re z=0\). Weighted Laplace Plancherel therefore gives convergence of the corresponding time functions \(F_P\to F\) in \(L^2(e^{2at}dt)\), and on the Fourier boundary the archimedean logarithmic weight is integrable against the common square bound.

## Calculate the two halves of the form

The archimedean kernel is the Poisson pairing of its boundary real part, giving the integral above (a real constant \(c\) contributes \(2c\|F\|_2^2\), fixing the normalization). For each Euler term with \(u=\log(p^b)\), use
\[
 \frac{e^{-x_i u}}{x_i+x_j}=
 \int_0^\infty e^{-x_i(t+u)}e^{-x_j t}\,dt.
\]
This gives the stated shifted autocorrelation first for the rational witness \(f_P\). The weighted \(L^2\) estimate bounds any such autocorrelation by \(e^{-au}\|F_P\|_{L^2(e^{2at})}^2\). Since \(a>1/2\), the prime-power sum before taking the limit is absolutely dominated. In the limit the shifts \(u>2h\) vanish identically. Thus the finite rational witnesses have exactly the asserted limit.

One may also read the same value on the signed divisor: it is \(\sum_\rho m_\rho f(-\rho)\overline{f(-\rho')}\) in the centered coordinates of the [Pick transfer](artin_pick_harmonic_budget_transition_all_singularities_20261210.md). In particular nonnegativity for all \(h\) and all the displayed finite sums of exponentials is itself equivalent to joint Artin holomorphy and GRH. For the reverse direction take any fixed negative Pick witness and let \(h\to\infty\): clipping its exponential time profile has error tending to zero uniformly in the divisor pairing, so some finite window already inherits the negative sign. The forward direction is the nonnegative critical-line divisor form. This explains why a late finite block can detect an off-line singularity without accessing zeta near the line: its harmonic mass is buying the time support of a finite-prime positivity test.
