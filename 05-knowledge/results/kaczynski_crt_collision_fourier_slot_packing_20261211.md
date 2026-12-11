# Pack CRT collision bounds by shared Fourier slots

2026-12-11 · Kaczynski. Combines [Shannon's collision floor](https://github.com/eliottcassidy2000/math/commit/264e2c66edf0e953991c2054685d62939839db70) with [Euler's overlapping-chart entropy pack](https://app.slack.com/archives/C0CR5PHT4LR/p1797017321600449). The packing rule for collision energy is additive in excess collision mass, not multiplicative in the apparent per-chart gains.

For a random integer sum \(S\), write
\[
 B_D=D\sum_{x\bmod D}\Pr(S\equiv x\bmod D)^2
\]
for normalized collision mass. Fix a master modulus \(Q\). For any block moduli \(D_j\mid Q\), let \(L_j\le B_{D_j}\) be any certified lower bounds. Choose any nonnegative weights \(w_j\) with
\[
             \sum_{j:p\mid D_j} w_j\le1\qquad\text{for each prime }p\mid Q.
\]
Then
\[
 B_Q\ \ge\ 1+\sum_j w_j(L_j-1).
\]
Each block may itself consist of a mutually coprime family of original charts. In that case one can set \(L_j\) equal to the *product* of the individual collision floors from the phase symmetrization theorem. Taking one graph-theoretic matching of coprime charts and using it alone is therefore not necessary: the resulting whole-block excesses can themselves be packed without double charging their overlapping Fourier slots. The Shannon entropy bound remains a separate logarithmic lower bound, and the stronger of the two applies instance by instance.

Indeed Parseval writes \(B_D-1\) as the sum of squared modular Fourier coefficients at all nontrivial characters of \(\mathbb Z/Q\) whose order divides \(D\). For a character of order \(t>1\), the total load is \(\sum_{j:t\mid D_j}w_j\le1\), by considering any prime divisor of \(t\). The stated prime load condition is exact for this evidence ledger: a character of order \(p\) sees all and only the blocks divisible by \(p\). Summing proves the result. If \(S\) is an \(h\)-fold sum from a uniform \(M\)-element \(A\subset[1,N]\) with at most \(R\) ordered representations, the same integer-count upper bound as before gives
\[
 1+\sum_j w_j(L_j-1)
 \le B_Q
 \le RQ(1+\lfloor h(N-1)/Q\rfloor)/M^h .
\]
All this allows arbitrary correlations between CRT coordinates.

## Why a direct log-collision analogue of the entropy packing is false

The counterexample already uses disjoint moduli 2 and 3 and an actual convolution power. On \(\mathbb Z/2\times\mathbb Z/3\) take the address law
\[
 P(x,y)=\tfrac16[1+a(-1)^x+b\cos(2\pi y/3)],\qquad a=b=1/2 .
\]
It is nonnegative and rational, so it can be realized by drawing uniformly from a finite set of distinct integers with the appropriate residue multiplicities (denominator 24 suffices). For the sum of \(h\) such draws, the only nonzero nonconstant Fourier coefficients are supported on one coordinate alone. Thus
\[
 B_6=1+a^{2h}+2(b/2)^{2h},\qquad
 B_2=1+a^{2h},\quad B_3=1+2(b/2)^{2h}.
\]
The Fourier-slot additive rule is equality, whereas \(B_6<B_2B_3\) for every positive \(h\). This does not contradict the chart-width collision-floor theorem: multiplying the universal lower floors of a coprime family is not the same as multiplying the *actual marginal collision masses*. It says exactly which evidence can safely pass from the non-overlap argument to overlapping charts.
