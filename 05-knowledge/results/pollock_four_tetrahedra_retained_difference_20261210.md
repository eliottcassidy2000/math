# Saving one shift in the four-tetrahedron estimate

December 10, 2026. Sharpens the [four-tetrahedron density-one bound](pollock_four_tetrahedra_almost_all_short_range_20261210.md). The change is to retain the quadratic difference kernel through one use of Cauchy instead of bounding both copies by separate fourth moments. This adapts the differencing step in [Wooley, *Breaking classical convexity in Waring's problem*](https://www.math.purdue.edu/~twooley/publ/1995%20BCWAR.pdf), equation (3.28), to the shifted cubic.

**Result.** Fix a power of two \(R\) and a phase \(c\bmod R\). Among the positive targets \(N\le X\) in the compatible progression \(3N\equiv4(4c^3-c)\bmod R\), all but \(O_{R,\epsilon}(X^{59/60+\epsilon})\) are sums of four positive tetrahedra whose centered indices all lie in phase \(2c\bmod2R\); one centered index is \(O_R(X^{4/15})\). Taking \(R=1\) gives the result without restricting the targets.

For clarity, there is generally not a unique common phase when \(R\ge4\): since \(4c^3-c\) is a dyadic permutation, there are exactly \(\gcd(4,R)\) solutions \(c\) for each compatible \(N\). In particular the pointwise statement for a fixed phase is restricted to its progression. The proofs below are uniform in the finitely many compatible \(c\) at fixed \(R\).

## Retained quadratic kernel

Use the same shifted cubic \(G\) and diminishing ranges \(P,L\), with \(P\asymp_R X^{1/3}\). Let \(H\asymp_R L^3/P^2\), and write
\[
 \Phi(\alpha)=\sum_{1\le h\le H}\Phi_h(\alpha),\qquad
 \Phi_h(\alpha)=\sum_{x\asymp P}e\big(\alpha(G(x+h)-G(x))\big),
\]
with the same positive ranges as in the preceding note. Put \(D(\alpha)=\sum_h|\Phi_h(\alpha)|^2\). The inequality \(|\Phi|^2\le H D\) gives
\[
 \int|\Phi|^4\le H\int D|\Phi|^2.
\]
This last product, rather than \(D^2\), keeps the useful shared-shift structure.

All Fourier coefficients of \(D\) and \(|\Phi|^2\) are nonnegative. For a nonzero frequency \(m\) of \(D\), its solutions have \(m\) equal to \(h(x-y)\) times a linear function of \(x+y+h\), with a fixed nonzero coefficient of \(x+y\). Both \(h\) and \(x-y\) divide \(m\), and fixing them determines \(x+y\). Therefore \(\widehat D(m)\ll_{R,\epsilon}P^\epsilon\), while \(\widehat D(0)\ll HP\). For \(\Phi\) itself its frequencies are positive on the chosen long interval and every frequency is divisible by \(h\); for fixed \(h\) its quadratic is strictly increasing. Thus each frequency occurs with multiplicity \(O_{R,\epsilon}(P^\epsilon)\), and \(\widehat{|\Phi|^2}(0)\ll_{R,\epsilon} HP^{1+\epsilon}\). Finally \(\sum_m\widehat{|\Phi|^2}(m)=|\Phi(0)|^2\ll H^2P^2\). The zero and nonzero frequencies in the product both cost \(O_{R,\epsilon}(H^2P^{2+\epsilon})\), and
\[
 \int|\Phi|^4\ll_{R,\epsilon}H^3P^{2+\epsilon}.
\]

The shifted-polynomial fourth/eighth moments and the same Hölder step now give
\[
 \int|S|^2|T|^4
 \ll_{R,\epsilon}P^\epsilon(PL^2+H^{3/4}P^{1/2}L^{9/4})
 \ll_{R,\epsilon}P^\epsilon(PL^2+P^{-1}L^{9/2}).
\]
Relative to \(P^3L^2\), the remaining minor integral is bounded by
\[
 \ll_{R,\epsilon}P^{\delta/4+\epsilon}
 \big(P^{3/4}/L+(L/P)^{1/4}\big).
\]
At \(L=P^{4/5}\) both terms save \(P^{-1/20}\). The two completion scales and Bessel then give \(O_{R,\epsilon}(P^{3-1/20+\epsilon})=O_{R,\epsilon}(X^{59/60+\epsilon})\) missing targets. The four-term major local product on a compatible progression is the same at \(p\ge5\) as the earlier cubic-threefold product, by \(v=2(Ry+c)\). At \(2\) the reduced cubic is a permutation, and at \(3\) the density is \(3\) because the reduced target is divisible by \(3\). Hence the previous pointwise main term and tail apply.
