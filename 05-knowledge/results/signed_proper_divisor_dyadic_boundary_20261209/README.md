# The sign changes at the dyadic boundary, not at the change of fields alone

Start from the [signed Ferrers/aliquot calculation](../reciprocity_ferrers_signed_aliquot_metagraph_20261209.md). For square products \(AB=M^2\), retain \(\chi(A)=\chi_4(\operatorname{oddpart}A)\), the dyadic Hilbert sign. Weight a divisor by \(A^u\), \(u>0\), and remove the one full divisor \(M^2\). The new calculation separates \(v_2(M)\), varies u, and tests what the function-field comparison actually needs to retain.

## 1. Remove the dyadic fiber and the integer sign flips

Let \(C_U,C_S\) be the absolute unsigned and signed leading constants at \(s=1+2u\), after removing the common pole \(\zeta(s-2u)\) (so the mass through M≤X is asymptotic to \(C X^{1+2u}/(1+2u)\)). For the odd-root family use \(C_U^o,C_S^o\) instead, with the leading mass of odd \(M^{2u}\) as unit. The old local factor with \(t=\chi(p)p^u\) is \((1+tx)/[(1-x)(1-t^2x)]\); hence
\[
\begin{split}
 C_U&=\frac{\zeta(1+2u)\zeta(1+u)}{\zeta(2+2u)},\\
 C_S&=\frac{\zeta(1+2u)L(1+u,\chi_4)}
              {(1-2^{-1-u})\zeta(2+2u)},\\
 C_U^o/C_U&=C_S^o/C_S
       =\frac{1-2^{-1-2u}}{1+2^{-1-u}}.
\end{split}
\]
These asymptotics hold for every fixed u>0. The remaining Euler products converge absolutely at \(s=1+2u\) (use absolute values of the convolved local factors); convolve with the square-power weight and use dominated convergence. For the odd case use the sum of \(a^{2u}\) over odd a, with half the leading coefficient. Removing the full divisor subtracts 1 in the appropriate unit.

At u=1 the negative proportions of **proper-divisor weight** are:
\[
\begin{array}{c|rr}
 &\text{signed proper constant in its own unit}&\text{negative fraction}\\\hline
\text{all roots}& C_S-1=0.356394\ldots &28.4502\%\\
\text{odd roots}& C_S^o-1=-0.050524\ldots &59.0598\%\\
\text{even roots}&2C_S-C_S^o-1=0.763313\ldots&22.2428\%
\end{array}
\]
For the even line subtract the odd contribution from the all-root leading mass; each root parity has half the base mass. In particular **65% over \(\mathbb F_3[t]\) has the same sign as the integer odd-root sector**, not the opposite sign. The pooled integer series is a mixture of genuinely different boundaries.

This is not unique to weight one. At fixed \(v_2(M)=j\) the signed proper constant in its own unit is
\[
 C_S^o\sum_{a=0}^{2j}2^{-ua}-1.
\]
Factor the p=2 divisor sum directly, subtract the top divisor, and normalize by \(M^{2u}\) within the stratum. For **every u>0 and j≥1** this is positive: \(C_S^o>\!1-3^{-1-u}\) by the first alternating-series bound on \(L(1+u,\chi_4)\) and \(\zeta_{\rm odd}(1+2u)>\zeta_{\rm odd}(2+2u)\). Then \((1-3^{-1-u})(1+2^{-u})>1\). On the other hand \(C_S^o<1\) for **every u≥1**. Use \(L(1+u,\chi_4)\le1-3^{-1-u}+5^{-1-u}\) and
\[
 \zeta_{\rm odd}(1+2u)-1\le 3^{-1-2u}\bigl(1+3/(4u)\bigr)
 <3^{-1-u}-5^{-1-u}.
\]
The first bound is the one-sided integral test on odd sites. For the second, divide by \(3^{-1-u}\) and compare \((1/3)(1+3/4)<1-(3/5)^2\). Multiplying \(1-a\) by a factor strictly less than \(1+a\) proves the negative odd-root sign.

## 2. The function-field sign has a weight threshold

For \(q\equiv3\bmod4\) use weight \(q^{u\deg A}\), monic roots M of degree n, and sign \((-1)^{\deg A}\). Put \(x=q^{-u}\). The signed generating series in root degree is
\[
 \frac{1-q^{1+2u}z^2}{(1-qz)(1-q^{1+2u}z)(1+q^{1+u}z)};
\]
the unsigned series replaces the last plus by a minus. At the leading pole, after dividing out \(q^{(1+2u)n}\), the signed coefficient is \((1-x^2/q)/[(1-x^2)(1+x)]\); the unsigned coefficient has \(1-x\) instead of \(1+x\). Subtracting the full divisor once gives the exact sign test for the limiting signed proper constant:
\[
 \operatorname{sgn}\bigl(x^2+(1-1/q)x-1\bigr).
\]
For \(q=3\) the critical weight is \(u_*=-\log_3((\sqrt{10}-1)/3)=0.29805797\ldots\). Weights above it give a negative signed proper constant, those below it positive. At criticality the leading pole cancels; the exact proper coefficients eventually alternate by n because the next pole is at \(-q^{-(1+u_*)}\) with coefficient
\[
 \frac{1-1/q}{(1+q^{-u_*})(1+q^{u_*})}>0
\]
in the partial fraction \(1/(1+q^{1+u_*}z)\). The old 65% statistic is recovered at u=1. This is a comparison of specified weighted ensembles, not a theorem of identical arithmetic measures.

## Companions and replay

[Tree and matrices](TREE_AND_MATRICES.md) gives the duplicate correction on ternary branches, a marked bijection of the two twenty-address sets, and exact lift/integrality constraints. [Artin–Tate boundary](ARTIN_TATE_BOUNDARY.md) identifies the one proper-divisor quotient line and distinguishes inertia filtering from the filled and deleted dyadic boundaries. [Replay](replay.js) checks the four integer weights to root 40,000, obtains the finite-field share by exact degree coefficients, and verifies all twenty graph addresses.
