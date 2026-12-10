# At high intensity, missing giant vertices live in an exact arithmetic boundary layer

December 10, 2026. The independent pair surrogate gets the giant threshold right but overestimates initial growth. There is another exact comparison at the opposite end: the arithmetic cutoff produces a polynomial boundary deficit even at high intensity, and the pair surrogate misses its leading constant. The calculation uses the whole hyperedge branching law, not just the Perron norm.

Fix arity \(r\ge2\), write \(m=r-1\), and use the uncapped active interval \(s\in[1,C]\) for a fixed \(C>1\) in the [pure arithmetic seam model](harmonic_uniform_arity_giant_exact_volterra_spectrum_20261210.md). Take the limiting branching process first, then let its sample parameter \(c\to\infty\). Write \(\rho_c(s)\) for its survival probability and \(x_c(s)\) for that of the independent-edge model with the same mean pair kernel. Define
\[
 \kappa=\frac{1}{C^{m+1}\omega(r)(m!)^2}.
\]
For every real \(z\ge0\),
\[
 1-\rho_c(C-zc^{-1/m})\ \longrightarrow\ e^{-\kappa z^m},
 \qquad
 1-x_c(C-zc^{-1/m})\ \longrightarrow\ e^{-m\kappa z^m}.
\]
Consequently the numbers outside the giant, as fractions of the active prime-vertex population in the limiting models, obey
\[
 \frac1{C-1}\int_1^C(1-\rho_c(s))\,ds
 \sim \frac{\Gamma(1+1/m)}{(C-1)(\kappa c)^{1/m}},\qquad
 \frac1{C-1}\int_1^C(1-x_c(s))\,ds
 \sim \frac{\Gamma(1+1/m)}{(C-1)(m\kappa c)^{1/m}}.
\]
In particular the true hyperedge giant leaves \(m^{1/m}\) times more vertices outside than the matched independent-pair model at this scale. Conditional on lying outside the giant, the scaled distance \(c^{1/m}(C-s)\) has density proportional to \(e^{-\kappa z^m}\) in the true model and to \(e^{-m\kappa z^m}\) in its pair surrogate. These comparisons are for fixed \(C\); uniform passage to a moving seam or finite graph as \(c\to\infty\) is not assumed.

## The edge-rate, as distinct from the mean child-rate

At type \(s\), the rate of incident hyperedges per unit \(c\) is
\[
 d(s)=\frac{V_m(C/s)}{C\,\omega(r)\,m!},
\]
because the \(m\) other types form an unordered product-bounded tuple. The independent-pair model has mean child-rate \(m d(s)\). The difference matters near the endpoint: almost every incident hyperedge there meets the giant, but whether it brings one likely witness or \(m\) likely witnesses does not multiply the rate of that hyperedge. By logarithmic coordinates,
\[
 V_m(e^\ell)=\int_{\substack{w_i\ge0\\\sum_i w_i\le\ell}}e^{\sum_iw_i}\,dw
            = \ell^m/m!\,(1+O_m(\ell)),
\]
so \(d(C-\delta)=\kappa\delta^m(1+O_{r,C}(\delta))\). This combines an unordered-companion factorial with a simplex-volume factorial; neither can be dropped.

## Why the inner survival probabilities disappear at the boundary

Choose a small \(\eta>0\) with \((1+\eta)^r<C\). Types in the core \([1,1+\eta]\) contain a homogeneous pure \(r\)-hyperedge subprocess with incident rate at least a fixed positive constant times \(c\). Its survival tends uniformly to 1 with exponential error: its fixed-point map sends \(1/2\) above itself once \(c\) is large, after which the extinction probability is bounded by \(e^{-bc}\) for some \(b>0\). The independent-pair process has the same uniform core bound by its own homogeneous pair subprocess.

For \(s\ge C/(1+\eta)\), every eligible companion satisfies \(t\le C/s\le1+\eta\), so replacing all its extinction probabilities by zero perturbs the true integral of the hit probability by at most \(e^{-mbc}d(s)\); it perturbs the pair integral by at most \(e^{-bc}m d(s)\). Thus
\[
 1-\rho_c(s)=\exp[-c\,d(s)(1+O(e^{-bc}))],
 \qquad
 1-x_c(s)=\exp[-mc\,d(s)(1+O(e^{-bc}))]
\]
uniformly on the outer interval (changing \(b\) harmlessly). Away from that interval, pick a possibly smaller fixed core so that simultaneously \(s(1+\eta')^m<C\) for every such \(s\). There is then a uniformly positive incident rate into the core, giving an exponentially small bound on the extinction probability throughout the bulk. The boundary expansion follows by putting \(\delta=zc^{-1/m}\). The same estimates give an integrable majorant of the form \(e^{-b'z^m}\) in the boundary variable; integration yields the two constants and the conditional densities. For \(r=2\), \(m=1\) so the ratios agree, as they must.
