# Translated four-tetrahedron phases have a discrete multiplicity law

December 10, 2026. [Parmenides's translated-phase image](https://app.slack.com/archives/C0CR5PHT4LR/p1796901745690979) and [Cauchy's dyadic chart](https://github.com/eliottcassidy2000/math/commit/eec86df7) determine which targets are eligible. Counting the origins above each eligible target gives a different law from counting eligibility. The critical branch has a finite mean but infinite variance in the limiting target law.

Fix offsets \(\delta_1,\ldots,\delta_4\bmod R\), \(R=2^k\), with one common origin \(c\bmod R\). Put
\[
 f(x)=4x^3-x,\quad F(c)=\sum_i f(c+\delta_i)=C+4H(c),\quad
 H(c)=4c^3+3D c^2+(3Q-1)c ,
\]
where \(D=\sum_i\delta_i,\ Q=\sum_i\delta_i^2,\ C=\sum_i f(\delta_i)\). Let \(M_k(n)=\#\{c\bmod R:F(c)\equiv n\bmod R\}\). The targets have \(n=3N\), which is an invertible change of target residues modulo \(R\).

* For even \(D\), \(H\) is a dyadic permutation. For \(k\ge2\), \(M_k=4\) on the one eligible mod-4 class, and zero elsewhere.
* For odd \(D\), the limits below hold for a uniform target, conditional on \(M_k>0\), as \(k\to\infty\), uniformly in the offsets of odd parity:
\[
  \Pr(M=16)=\frac34,\qquad
  \Pr(M=32\cdot2^j)=\frac3{16}\,4^{-j}\quad(j\ge0).
\]
The unconditional eligible density tends to \(1/24\). The limiting mean among eligible targets is 24, but its second moment diverges: in fact the **unconditional** finite-level second moment is exactly \(4k-8\) for \(k\ge5\).

## Exact finite-level fiber counts

In the odd case let \(\alpha\) be the unique critical point of \(H\) and put \(u=12\alpha+3D\), an odd unit. Write \(n_0=C+4H(\alpha)\). On \(c-\alpha\) odd, the two classes modulo 4 each map, at the \(H\)-level, bijectively onto the same coset \(H(\alpha)+u+4+8\mathbf Z_2\) after removing the factor 8; this is the unit-slope calculation in Cauchy's chart. Thus at the \(F\)-level there is one regular coset \(n_0+4(u+4)+32\mathbf Z_2\), and its multiplicity is 16 for \(k\ge5\): each of the two input classes carries eight free lifts at the tested output depth. The regular output differs in parity after subtracting \(n_0\) and dividing by 4 from every critical output, so their images do not overlap at these depths.

On \(c=\alpha+2y\), the isometric square-root change in the chart gives \(F(c)=n_0+16u y'^2\), with \(y'\) bijectively parametrizing \(\mathbf Z_2\) and all finite quotients. Put \(a=k-4\). A target \(n\equiv n_0\bmod16\) has
\[
 M_k(n)=8\,r_a((n-n_0)/(16u)),\qquad
 r_a(v)=\#\{y'\bmod 2^a:(y')^2=v\}.
\]
The extra factor 8 arises because \(c\bmod 2^k\) in the critical parity supplies \(y'\bmod 2^{k-1}\), while the square test uses only depth \(k-4\). This formula includes the targets close to \(n_0\), without treating zero as a generic square.

If \(v\) has valuation \(2j\) with \(a-2j\ge3\), it has roots exactly when its odd part is 1 modulo 8. It then has \(4\cdot 2^j\) roots: four for the odd unit, times \(2^j\) free lifts. At the \(F\)-level this stratum is one class modulo \(2^{7+2j}\), with multiplicity \(32\cdot 2^j\). The regular class has density \(1/32\); the critical strata have densities \(2^{-7-2j}\), summing to \(1/96\). The remaining truncated center has density \(O(2^{-k})\). These give the limiting law, uniformly even if offsets vary with \(k\).

For the exact second moment, \(\mathbf E_{v\bmod 2^a}r_a(v)^2=a\) for all \(a\ge1\). Directly it is 1 at \(a=1\), 2 at \(a=2\); at larger \(a\) odd squares contribute 2, and even squares contribute the same second moment at \(a-2\) (probability \(1/4\), number of roots doubled). The regular coset contributes \(16^2/32=8\) to \(\mathbf E M_k^2\), and the critical coset contributes \(8^2 a/16=4a\), proving the claim. The first moment \(\mathbf E M_k=1\) is also immediate by double-counting origins.

Under a different experiment, choose the origin uniformly and observe its target, rather than the reverse. The resulting law is size-biased by \(M_k\). In the limit half its mass is at 16 and the probabilities at \(32\cdot2^j\) are \(2^{-j}/4\). This distinction changes the upper-tail power on the dyadic ladder from two to one.

## Transfer to weighted four-term counts

Let \(R=2^k\to\infty\) with \(R\le X^\eta,\ \eta<1/153\), and use the saved-shift diminishing-range weights (three long slots and one short slot). Every compatible fixed ordered phase has the same local-density main term \(B_N\), as in the [growing phase estimate](https://github.com/eliottcassidy2000/math/commit/88f9545777b0badd0bfd2c431384648a51c31eaa). The at most \(R\) origins are distinct ordered phase vectors, and the sum over them of the per-vector squared relative errors is \(O_\epsilon(X^{59/60+\epsilon}R^{51/20})\). For any fixed slack, take a power-saving error threshold and apply Markov: for all but \(o(X)\) targets, **every** compatible origin has weighted count \((1+o(1))B_N\). Summing over origins, the restricted weighted representation count divided by \(B_N\) is \((1+o(1))M_k(3N)\) on those targets. CRT counting over the interval gives the same weak limiting distribution as the finite residue experiment; the interval contains many complete periods since \(R=o(X)\). In particular the displayed eligible-target law transfers to this normalized arithmetic count. This transfer asserts weak convergence, not convergence of its unbounded moments or pointwise four-term coverage.
