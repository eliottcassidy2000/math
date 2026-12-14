# Rational divisor shifts give a quartic-log near-quarter Erdős–Straus sieve

For every fixed \(A>0\), some \(c_A>0\) gives the following: with at most
\[
O_A\!\left(X\exp[-c_A(\log\log X)^4]\right)
\]
exceptions, primes \(p\in[X,2X]\) have an Erdős–Straus representation whose smallest denominator \(x\) satisfies \(0<4x-p\le(\log X)^A\). This concerns the restricted first-denominator window, not the full exceptional set or every prime.

This replaces the smooth signed factors in the [previous packet sieve](https://github.com/eliottcassidy2000/math/commit/6ed39b48c9d92ce68b1816f9450703abdaa652ba) by a **dense bank of reduced ratios**. In contrast, the [single square-divisor bank](https://github.com/eliottcassidy2000/abstract-structures/blob/af2235eee01e5fbf07ce89a79aca7661a6dbf23c/abstract-concepts/erdos242-square-divisor-short-window-cubic-log-sieve.md) has only one harmonic summation.

## Arithmetic and distinctness

For \(p=1\bmod4\), take an odd residual \(m=3\bmod4\) and \(x=(p+m)/4\). Choose positive \(a,b\le S\) with \((a,b)=1\). If an auxiliary prime \(q>S\) obeys \(qab\mid x\) and \(q=-b/a\bmod m\), the two integers \(pxqa/b\) and \(pxb/(qa)\) both reduce to \(-px\bmod m\) and multiply to \((px)^2\). They give \(y,z>x\) by the standard hyperbola identity, since \(p>m\). In the sieve below \(m\) is coprime to \(ab\). For fixed \(m>2S^2\), the reduced ratios \(b/a\) are distinct modulo \(m\): the cross-difference is either zero exactly (forcing the same pair), or nonzero of magnitude at most \(S^2\). Thus each admissible pair contributes its own auxiliary-prime class. Conversely for each fixed \(q>M\), different rows give distinct forbidden residues \(p=-m\bmod q\).

## Uniform reciprocal-prime mass

Write \(L=\log\log X\), \(M=(\log X)^A\), choose \(0<\delta<\min(1,A/2)\), and set \(S=\lfloor(\log X)^\delta\rfloor\), \(H=\lceil 3S^2\rceil\), \(B=4\operatorname{lcm}(1,\ldots,S)\). Work in each unit cell \(p=r\bmod B\) with \(r=1\bmod4\). Nonunit cells contain no prime here. Since \(a,b\) are coprime, \(4ab\mid B\); whether \(ab\mid x\) is fixed by \(m=-r\bmod4ab\), which also implies \((ab,m)=1\).

In a cell use all pairs and all such residuals \(H\le m\le M\). With \(Y=\exp((\log X)^{1/2})\), \(Z=\exp(\log X/L^6)\), the [Siegel–Walfisz estimate](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf) and partial summation give the mass of each pair/residual class as \((\log\log Z-\log\log Y)/\varphi(m)\), with total error \(o(1)\) uniformly over cells: all moduli are \(\le M\le(\log Y)^{2A}\) and the number of pairs/residuals is at most \(MS^2\), polylogarithmic. Let \(\nu_r(q)\) count the forbidden residues of \(p\) associated to \(q\). By the two distinctness checks,
\[
\begin{aligned}
\sum_{Y<q\le Z}\frac{\nu_r(q)}q
&\ge (L/2+O(\log L))
\sum_{\substack{a,b\le S\\(a,b)=1}}
\sum_{\substack{H\le m\le M\\m=-r\ (4ab)}}\frac1m+o(1),\\
\sum_{\substack{H\le m\le M\\m=-r\ (4ab)}}\frac1m
&=\frac{\log(M/H)}{4ab}+O(1/H).
\end{aligned}
\]
The progression estimate follows by comparing the decreasing summand to the integral over intervals of mesh \(4ab\); the absolute error is uniform in the cell and mesh. The total of its errors is \(O(S^2/H)=O(1)\). By Möbius inversion,
\[
\sum_{\substack{a,b\le S\\(a,b)=1}}\frac1{ab}
=\sum_{d\le S}\frac{\mu(d)}{d^2}\left(\sum_{j\le S/d}\frac1j\right)^2
=\frac{(\log S)^2}{\zeta(2)}+O(\log S).
\]
The last equality uses absolute convergence of \(\sum (1+\log d)^2/d^2\) and the harmonic sum estimate. As \(\log(M/H)=(A-2\delta)L+O(1)\), the mass in every cell is at least
\[
\left[\frac{\delta^2(A-2\delta)}{8\zeta(2)}+o(1)\right]L^4.
\]

## Complete the sieve

In each cell retain whole auxiliary primes until a mass \(\lambda=cL^4\) is attained, for a fixed \(c>0\) below the displayed coefficient. Overshoot is at most \(M/Y\). Since \(B\le4S^S=X^{o(1)}\) and the auxiliary primes exceed \(S\), the upper Bonferroni truncation at even \(k\asymp_A L^4\) from the [baseline argument](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f) applies verbatim: CRT rounding errors sum to at most \(B(1+(M+1)Z)^k=X^{o(1)}\); the omitted main term is at most \(\mu^{k+1}/(k+1)!\), which is \(O(e^{-2\lambda})\) with sufficiently large truncation constant. The surviving main term summed over the cells is \(O(Xe^{-\lambda})\). The class \(p=3\bmod4\) has the direct \(m=1\) solution.

The crucial resource distinction is that both coordinates \(a,b\) cost only a **single copy each** and are coprime. Their product divides the fixed modulus for the cell. Thus the second harmonic factor is earned without assuming that distinct small-divisor events, or distinct successes for one row, are independent. No use of the two other legal divisor targets is needed.
