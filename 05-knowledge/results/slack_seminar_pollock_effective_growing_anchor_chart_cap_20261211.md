# Effective Pollock chart caps with a slowly growing anchor

December 11, 2026. [Euler's fixed-band offset-one argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796951685227699) uses Siegel when three root positions differ. [Hadamard's five-chart arithmetic](hadamard_pollock_fixed_anchor_five_chart_ramified_phase_20261211.md) then studies two repeated root pairs. An explicit elliptic height argument makes the first step effective and uniform in a growing anchor.

Fix a normalized cusp-deficit bound \(K\). For sufficiently large \(N=H^{1/3}\) (depending only on \(K\)), suppose a squarefree field in the band has one chart of nonzero absolute offset
\[
 1\le s\le(\log N)^\eta,\qquad \eta=\frac1{12\cdot10^8}.
\]
Then it has at most five different centers in that band. If \(s\) exceeds a constant depending only on \(K\), it has at most **three**. Any five-center configuration in this large-height range has an anchor and two reciprocal gap pairs \(h h'=16s^2\) in distinct rational square classes. For any fixed anchor the exclusions of all other root patterns are effective. This theorem is only a necessary center bound.

**Reduction.** In this band every relevant center \(C\) is \(3N+O_K(\sqrt N)\) and every offset is \(O_K(\sqrt N)\), by the cusp height formula. The difference-of-squares identity then bounds the difference between any two centers by \(O_K(1)\). If \(c\) is the anchor, a smaller center \(c+h\) with fixed negative \(h\ne0\) would have
\[
 16j_h^2=16s^2+2hc+h^2<0
\]
for large \(N\), since \(s^2\) is polylogarithmic. Thus all other centers have positive even gaps \(h\le C_K\). The polynomial \(16s^2+2hc+h^2\) in \(c\) has root \(-h/2-8s^2/h\). Distinct gaps share a root iff their product is \(16s^2\), so a root group has size at most two. If \(s>C_K/4\) there can be no repeated root group.

**Effective exclusion of three distinct roots.** For any three gaps with distinct roots, multiply their three square identities to get
\[
 W^2=L c^3+B c^2+E c+D_0,\qquad W=\prod_i(4j_{h_i}),\quad L=8h_1h_2h_3 .
\]
The cubic is separable. The change \(X=Lc,Y=LW\), then \(X'=9X+3B,\ Y'=27Y\), gives a nonsingular monic short Weierstrass equation with integer coefficients of size \(O_K((1+s)^6)\). This follows directly from the coefficients of the product: \(B=O_K((1+s)^2)\), \(E=O_K((1+s)^4)\), \(D_0=O_K((1+s)^6)\); removing the square term makes coefficients of the same respective weighted sizes. Baker's effective bound for the size of an integral point, in the weak exponent form \(10^8\) quoted in [Pintér's paper](https://doi.org/10.1017/S000497270001460X), yields
\[
 \log\max(2,c)\ll_K (1+s)^{6\cdot10^8}.
\]
Under the stated polylog condition this is \(O_K(\sqrt{\log N})\), impossible for \(c\sim3N\) when \(N\) is large. This also gives an effective upper cutoff in \(c\) for any forbidden triple at fixed \(s,K\). Thus at most two root groups survive, at most four other centers, and with no reciprocal pair at most two other centers.

Finally if there are two reciprocal pairs, choose one gap from each, \(h_1,h_2\). Their offsets satisfy the conic
\[
 \frac{8j_{h_1}^2}{h_1}-\frac{8j_{h_2}^2}{h_2}=\alpha_{h_2}-\alpha_{h_1}\ne0
 \quad\text{where }\alpha_h=-h/2-8s^2/h.
\]
When \(h_1/h_2\) is a rational square this is a product of two integer-linear combinations equal to a nonzero bounded number after clearing fixed denominators. This gives a finite bound on the offsets for fixed \(s,K\) (and they must in fact have \(s\le C_K/4\), so the bound is uniform in the current statement). Thus two surviving paired classes must have nonsquare ratio. In that case the conic is a generalized Pell equation; its integral solutions still need the separate squarefree field gates. The argument leaves those Pell sieves untouched.
