# Late stable mixing moves mass from ordinary heights to a log-uniform tail

For the compensated live-prime marginal Z let f be its density, c=1/b, and f_s(z)=f(z) exp(-sz-psi(s)) with psi(s)=cs(log s+gamma-1). This is the exact tilt family of low-height recoveries. Put m_s=-psi(s)/s, the density-crossing point, and V_s=TV(f_s,f).

As s decreases to zero the sharp expansion through order s is
\[
 V_s=cs\left[\log(1/s)-\log\log(1/s)-\log c-\gamma+o(1)\right].
\]
There is also an exact spatial meaning to the leading logarithm. Normalize the positive parts of f_s-f and f-f_s to probability densities by dividing by V_s. The first, on z<m_s, converges in total variation to f: the tilt's excess lies at ordinary heights. Under the second, on z>m_s,
\[
 \frac{\log z}{\log(1/s)}\Longrightarrow\mathrm{Unif}[0,1].
\]
Thus the mass distinguishing the two models in the upper tail spends asymptotically equal amounts on equal logarithmic height intervals, not near a single saddle height.

## A tail estimate with an integrable remainder

The compensated Poisson sum has
\[
 \Pr(Z>z)=c/z+O_c(z^{-11/10}).
\]
To see this without a density asymptotic, split weights at z^(3/5). Two or more weights above this split have probability O(z^-6/5). The centered sum below the split has variance c z^(3/5); exceeding z^(9/10) in absolute value costs O(z^-6/5) by Chebyshev. The deterministic cutoff shift O(log z) is smaller than that margin. Off these exceptions the event Z>z agrees with existence of a weight above z unless a weight lies within O(z^(9/10)) of z, an event of probability O(z^-11/10). The Poisson void formula for weights above z gives the result.

## Total variation and its two sides

The normalized tail identity found from the likelihood crossing is
\[
 V_s=s\int_0^\infty e^{-st}\Pr(Z>m_s+t)\,dt.
\]
Replacing the tail by c/(m_s+t) costs O(s m_s^-1/10)=o(s). The main term is cs exp(sm_s) E_1(sm_s), with E_1(a)=integral from a to infinity of exp(-u)du/u. Its expansion is -gamma-log a+o(1) here and exp(sm_s) changes the bracket only by o(1). Substitution of m_s=c(log(1/s)+1-gamma) proves the formula.

For each fixed z, (f_s(z)-f(z))_+/V_s divided by f(z) tends to one: the numerator likelihood difference is asymptotic to s m_s, and V_s is asymptotic to the same. Both normalized densities integrate to one, so Scheffe gives the asserted total variation convergence.

For a fixed 0<a<1 let R=s^-a. On m_s<z<=R, one has
\[
1-\exp[-s(z-m_s)]=(1+o(1))s(z-m_s)
\]
uniformly as a relative estimate. Integration by parts and the tail estimate give
\[
 \int_{m_s}^R(z-m_s) f(z)\,dz
 = \int_{m_s}^R\Pr(Z>z)\,dz-(R-m_s)\Pr(Z>R)
 = c\log(R/m_s)+O(1).
\]
Thus the normalized positive tail mass below R tends to a. This determines the claimed uniform law, including the endpoints by monotonicity.

The two sides are the canonical residual laws in a maximal coupling of the tilted and equilibrium heights. The result is for the limiting stable clock, not a uniform-in-cutoff arithmetic coupling theorem.
