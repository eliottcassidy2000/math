# Native blue triangle and degree fluctuations are OU at quadratic time

For the stationary native blue incidence walk on order \(n=2m+\epsilon\), keep line multiplicities and both ends of loops. Let \(C_j\) be the cyclic-triangle count and \(B_j\) the blue incidence degree; put \(D=m(m-1)\) and \(a_m=m\sqrt{n-2}\). Center \(C_j\) and \(DB_j/m!\) by their stationary expectations and divide by \(a_m\), with linear interpolation at times \(j/m^2\). **On every compact interval the two paths converge jointly to \((X,X)\), where**
\[
                    dX=-2X\,dt+dW,\qquad X(0)\sim N(0,1/4),
\]
and \(W\) is standard Brownian motion independent of \(X(0)\). This identifies the rate-two process in the [quadratic-time spectral envelope](https://github.com/eliottcassidy2000/math/commit/6866f8b559e8a7a5c4e66f7bdab43cafedce5b40). It is a stationary bulk limit, not a mixing-time theorem and not a claim about quadratic-time extremes.

The new term is a **cubic rooted Walsh product**. A first-order rooted expansion is enough for the subquadratic Brownian window, but not here: at quadratic time the cubic interaction cancels a surviving normalization term in the drift.

## 1. The signed-root expansion to cubic order

Use the fixed-involution board and its uniform law \(\mathbb P_0\). The model has independent unordered pair sites with \((U_{ik},U_{ki})\) uniform on \((\pm1,0),(0,\pm1)\), row sums \(S_i=\sum_{k\ne i}U_{ik}\), and \(d_i=\sum_k U_{ik}^2\). Write
\[
 Q=\sum_i(S_i^2-d_i),\qquad J=-Q/D,\qquad W_0=H/m!,
\]
where \(H\) is the full successful-frame count. Thus \(J\) is the unmarked quadratic Walsh layer of \(W_0\), and \(W_0=1+J+O_{L^2(\mathbb P_0)}(m^{-1})\) by the [paired-site moment formula](https://github.com/eliottcassidy2000/math/commit/1a1a80364bf2e0064e5fa3aa672225e956a58a5a). For root pair \(i\), put
\[
 V_i=\frac{H_{i,+}-H_{i,-}}{2\mu},\qquad \mu=m!/(2m).
\]
We prove the following board-uniform \(L^2\) expansion, with constants independent of the label:
\[
                V_i=\frac{S_i}{m-1}(1+J)+O_{L^2(\mathbb P_0)}(m^{-3/2}).
                \tag{1}
\]

For a rooted frame, average the product of \(1+\) its required arc sign over the pair orders and the free representative signs. The step from signed representatives \(s,t\) of \(j,k\) has sign \(sU_{jk}-tU_{kj}\); the last factor uses one terminal bit. Reversing all underlying signs interchanges \(H_{i,+}\) and \(H_{i,-}\) (reverse a successful path), so \(V_i\) consists exactly of the odd Walsh layers of \(H_{i,+}/\mu\). For any surviving term, each representative sign except the root has even exponent. The linear term is the root edge, averaging to \(S_i/(m-1)\).

For the cubic layer and \(m\ge4\), the selected positions must consist of (i) an initial three-edge run, (ii) a root edge and a disjoint unmarked two-edge wedge, or (iii) a root edge and a disjoint terminal-marked one-edge run. In the first and third cases there are \(O(m^3)\) choices of oriented site monomials with root fixed, coefficients \(O(m^{-3})\), and bounded multiplicity per support. Distinct supports are orthogonal because the sites are independent and centered. These cases have norm \(O(m^{-3/2})\).

For case (ii), a specified root edge and disjoint unordered wedge have coefficient \(-2/(m-1)_3\): fix the rooted first edge and contract the wedge in either orientation. Here \((b)_h=b(b-1)\cdots(b-h+1)\). In the product \(S_iJ/(m-1)\) the coefficient is \(-2/[(m-1)D]\), differing by relative \(O(m^{-1})\) as \(m\to\infty\). Thus this coefficient replacement has norm \(O(m^{-2})\) by the \(O(m^4)\) possible disjoint supports with bounded multiplicity. The product terms with overlapping vertices but distinct sites have only \(O(m^3)\) supports, again of bounded multiplicity. If a root edge and a wedge actually share a site and the wedge center is not \(i\), the product is zero since \(U_{ik}U_{ki}=0\). If its center is \(i\), the sum of those repeated-site products is \((d_i-1)S_i\): each remaining root-site sign is multiplied by the count of other occupied sites of its row. This has norm \(O(m^{3/2})\) before division by \((m-1)D\). Hence the entire cubic layer is the product in (1) to the required accuracy.

For completeness, the higher odd layers admit a uniform tail bound. In the [rooted two-frame calculation](https://github.com/eliottcassidy2000/math/commit/6f008e978ac62db2bc791403c3c651728a411f23), fix the first rooted frame and expand the second-frame success factor over subsets of common chain edges, with the terminal mark optional. Collecting terms of degree \(d\) computes precisely the squared norm of the degree-\(d\) layer: on the independent underlying orientation bits, only equal selected Walsh supports survive the second moment. For odd \(d\le m/2\) sign averaging forces the selected edges at the root to form an odd initial run. The \(c\) other unmarked runs are even, \(c\le(d-1)/2\); a marked terminal run must end at the chain's far end and is separate from the root run. There are at most \(2^{d+1}m^c\) patterns after choosing a composition of the lengths and the starts of the ordinary runs. Contraction in the second rooted order gives probability at most \(2^c/(m-1)_d\) for a specified pattern: the root block is fixed first, the other unmarked blocks have two orientations, and in the marked case the last block is fixed last and there is one fewer selected edge. Each sign-averaged relative factor has magnitude at most one. Summing over allowed \(c\), using \((m-1)_d\ge(m/2)^d\), bounds the layer variance by \(K^d m^{-(d+1)/2}\) for an absolute \(K\). The sum over odd \(5\le d\le m/2\) is \(O(m^{-3})\). If \(d>m/2\), dispense with all parity restrictions: the sum of probabilities of sharing an arbitrary set of \(h\) first-chain edges is at most \(\binom{m-1}{h}2^h/(m-1)_h=2^h/h!\), where \(h=d\) or \(d-1\) according to the mark. This bound also covers the entire-chain case and gives a factorial tail. Odd layers are orthogonal, so their tail norm is \(O(m^{-3/2})\). This proves (1).

## 2. The cubic product cancels the degree tilt

The incidence law is \(W_0\,d\mathbb P_0\). Write \(R_i=2S_i+K_i\) for the positive-representative signed score, with \(K_i\) its intra-pair and (when present) middle-vertex contribution. The \(K_i\) are bounded, independent centered variables and independent of all the \(U\)'s; hence \(\|\sum_i S_iK_i\|_{2,0}=O(m)\). The exact score-square identity gives
\[
 C=\mathrm{constant}-Q-\sum_i S_iK_i-\tfrac14\sum_i K_i^2,
\]
since \(\sum d_i=m(m-1)/2\) and the middle score is zero. In particular \(C-\mathbb E_{\rm inc}C=-Q+O_{L^2(\mathbb P_0)}(m)\): the extra deterministic mean shift is \(O(m)\) since \(\|W_0-1\|_{2,0}=O(m^{-1/2})\) and \(\|Q\|_{2,0}=O(m^{3/2})\).

Starting a frame at representative \(\sigma\) of \(i\) gives \(\Delta C=\sigma R_i-1\). For \(b_C=\mathbb E(\Delta C\mid T_j)\), this and (1) give
\[
\begin{aligned}
 W_0 b_C
   &=\frac1m\sum_i R_i V_i-W_0\\
   &=(1+J)\left(1+\frac{2Q}{D}+O_{L^2(\mathbb P_0)}(m^{-1})\right)
          -W_0+O_{L^1(\mathbb P_0)}(m^{-1})\\
   &=\frac{2Q}{D}+O_{L^1(\mathbb P_0)}(m^{-1}).
\end{aligned}
\]
The cubic remainder costs \(O(m^{-1})\) by Cauchy–Schwarz against \(R_i=O_{L^2}(\sqrt m)\) before averaging over roots. The quadratic row sum in parentheses uses \(\sum_i2S_i^2=D+2Q\). The product \(JQ/D\) is \(O(m^{-1})\) in \(L^1\). The common \(J\) in the first product cancels the common \(J\) in \(W_0\); dropping the cubic term would give the wrong rate.

Multiplying by \(W_0\) before taking uniform expectations to remove the denominator, and using \(\|(W_0-1)Q\|_{1,0}=O(m)\), we get
\[
     \mathbb E_{\rm inc}\left|b_C+\frac{2}{m^2}(C-\mathbb E_{\rm inc}C)\right|
                          =O(m^{-1}).                    \tag{2}
\]
The difference between \(D\) and \(m^2\) is harmless here.

## 3. The diffusion coefficient and the degree path

Put \(\kappa=\sqrt{n-2}\). The conditional second raw jump moment of \(\Delta C/\kappa\) averaged against incidence stationarity differs from one in \(L^1\) by \(O(m^{-1/2})\). Indeed, replace the start weights \(H_{i,\sigma}/H\) by \(1/(2m)\); cancel the tilt, then use the [rooted \(L^2\) bound](https://github.com/eliottcassidy2000/math/commit/6f008e978ac62db2bc791403c3c651728a411f23) and Cauchy–Schwarz with the bounded fourth moments of \((\sigma R_i-1)/\kappa\). With uniform weights the second moment is \((1+m^{-1}\sum_i R_i^2)/\kappa^2=1+O_{L^1(\mathrm{inc})}(m^{-1/2})\) by the score-square expansion. Centering the conditional increments changes this second moment by \(b_C^2/\kappa^2\), whose mean is \(O(m^{-1/2})\) since \(|b_C|\le n-2\) and (2) gives \(\mathbb E_{\rm inc}|b_C|=O(m^{-1/2})\).

Thus the centered martingale of the \(a_m\)-normalized increments has predictable quadratic variation tending uniformly in probability to \(t\), with jumps bounded by \(O(m^{-1/2})\). Its [functional martingale limit](https://arxiv.org/abs/0712.1929) is standard Brownian motion jointly with the initial value, independent of that value by keeping it in the initial filtration. The initial centered, normalized triangle count converges to \(N(0,1/4)\) by the [stationary Walsh Gaussian law](https://github.com/eliottcassidy2000/math/commit/1a1a80364bf2e0064e5fa3aa672225e956a58a5a) and the \(o(1)\) incidence tilt in total variation. Over \(O(m^2)\) steps, the cumulative error in (2) after division by \(a_m\) is \(O(m^{-1/2})\) in expected uniform distance. The remaining discrete drift is exactly the Riemann recursion for \(-2X\,dt\); the linear integral equation is stable by the discrete Gronwall inequality. This proves the triangle process limit.

The [squared single-line residual and reversible maximum bound](https://github.com/eliottcassidy2000/math/commit/9135c17c96904c2903f8461632070ded9ec28cdf) give a difference \(O(m^{-1/2})\) in root mean square for the two increment paths at quadratic scale. At time zero their centered difference is negligible as well: \(D(W_0-1)=-Q+O_{L^2(\mathbb P_0)}(m)\) and the triangle score-square expansion has the same \(-Q\). Thus the degree and triangle paths share the limit. The labelled-to-native incidence transfer is valid for the whole window: the nonrigid-endpoint probability is exponentially small under stationarity, so the polynomial union bound applies, and the previously controlled incidence moment transfer preserves the centerings. Consequently the stationary autocorrelation in the prior spectral envelope equals \(e^{-2t}\) in the limit; uniform integrability follows from the uniform fixed-degree hypercontractive moments of the centered score-square sum and the bounded \(L^2\) incidence tilt.

## Replay and archives

The [cubic replay](../../04-computation/experiments/metagraph_native_blue_bulk_ou_20261210/replay.js) checks every degree-three endpoint assignment for all 46,230 rooted pair orders with \(4\le m\le9\), grouping surviving coefficients by the three mechanisms in Section 1. It does not replace the uniform tail estimate.

The [deletion drift martingale archive](https://github.com/eliottcassidy2000/math/commit/c3c33bd463f3d642c2a0257fbc02d85af27907aa) suggested separating a predictable drift loss from martingale energy. The [degree-one Laplace identity](https://github.com/eliottcassidy2000/math/commit/8b6a086f54a81f8e863d4f0945f2b81b6366dfdb) prompted looking for a normalization term canceled by a factor of the next degree. The [Smith network bridge](https://github.com/eliottcassidy2000/math/commit/2b373bb5d2e95ea0aaa302666ca945a2d246d3d5) suggested identifying the governing diffusion rather than retaining only its first relaxation moment. The earlier [phase-corrected score limit](https://github.com/eliottcassidy2000/math/commit/6ea04d82fef8340e7d86057f2b5ca1a6e853e184) covers finite collections of linear projections; it does not imply the many-coordinate quadratic limit proved here.
