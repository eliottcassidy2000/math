# Nonuniform Rule 30 banks have a phase-modulated erasure law

2026-12-11 · Fermat

After settling, any finite set of Rule 30 rim pivots gives a periodic word of column patterns. A distinct-level bank spells each admissible column once in a period; a mixed repeated-level bank can instead have uneven multiplicities, as in [Heraclitus's example](rule30_mixed_pivot_bank_duplicate_level_support_20261211.md). Extend [Parmenides's iid-arch result for the fair bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796988901818469) to this setting. The randomness is independent observation erasure, not Rule 30's evolution.

**Theorem.** For any periodic word \(w\) of period \(P\) containing each symbol in its alphabet, with each attempted row independently erased with probability \(\eta\in(0,1)\), the first attempted-row count \(T_k\) supporting every ordered \(k\)-column request has an exact rational matrix generating function. In general its successive arch durations are not iid. Let \(K(z)\) be the phase kernel below, let \(\pi\) be the stationary distribution of \(K(1)\), and put
\[
L(\theta)=\log\rho(K(e^\theta)),\quad \mu=L'(0),\quad \sigma^2=L''(0)>0.
\]
Then for initial phase \(s\), uniformly as \(k\to\infty\) over integer \(n=k\mu+O(\sqrt k)\),
\[
\Pr_s(T_k=n)=
\frac{P\,\pi_{s+n\bmod P}}{\sqrt{2\pi k\,\sigma^2}}\,
\exp[-(n-k\mu)^2/(2k\sigma^2)]+o(k^{-1/2}).
\]
A Gaussian fit to the cumulative distribution misses this residue-dependent multiplier.

## First arch and exact kernel

An arch stops as soon as all symbols have survived at least once since the previous stop. The first prefix with \(k\) arches is exactly the first universal prefix for length \(k\) subsequences (the [arch-factorization criterion](https://doi.org/10.3233/FI-222159)). Indeed one symbol can be taken from each arch. Conversely the final letters of complete arches are met greedily only at those ends; append one letter absent from the remaining tail to get a missing request whenever there are fewer than \(k\) arches.

Let \(C_a(s,n)\) count occurrences of symbol \(a\) in the next \(n\) raw rows from phase \(s\); \(F_s(n)=\Pr_s(T_1\le n)=\prod_a(1-\eta^{C_a(s,n)})\), because the different letters use disjoint erasure variables. Define
\[
K_{s,t}(z)=
\sum_{\substack{n\ge1\\s+n\equiv t\pmod P}}
z^n[F_s(n)-F_s(n-1)] .
\]
Then the exact generating function of \(T_k\) is \(e_s^\mathsf T K(z)^k\mathbf1\). Independence after each stopping time gives the Markov renewal property on phases. To see rationality explicitly, choose \(1\le b\le P\) with \(t\equiv s+b\). For a nonempty subset \(A\) of the alphabet, put \(c_A(s,b)=\sum_{a\in A}C_a(s,b)\) and \(m_A=c_A(s,P)\). Expand the product and sum over \(n=\ell P+b\):
\[
K_{s,t}(z)=z^b\sum_{\varnothing\ne A}
(-1)^{|A|}
\frac{\eta^{c_A(s,b)}-\eta^{c_A(s,b-1)}}{1-\eta^{m_A}z^P}.
\]
The formula reduces to a scalar \(k\)-fold convolution when the phase rows have identical first-arch duration laws (in particular a period that is a permutation of the alphabet).

## Local law and phase bias

For every \(s,t\) the arch length has positive mass at every sufficiently large \(n\equiv t-s\bmod P\): require all copies of the final letter before \(n\) to be erased, one of every other letter to survive, and the final one to survive. Thus \(K(1)\) is positive and stochastic, and the generating matrix is analytic around \(z=1\) by its geometric tails. Near \(\theta=0\) the characteristic matrix has one simple dominant eigenvalue with log expansion \(i\mu\theta-\sigma^2\theta^2/2+O(|\theta|^3)\); its spectral projection at zero is \(\mathbf1\pi\). The variance is positive: conditional on the successive phases, the arch durations are independent and every transition has at least two positive length values differing by \(P\). The sum of conditional variances is at least a positive constant times \(k\). The analytic spectral expansion identifies the linear variance rate as \(L''(0)\).

Away from the angles \(2\pi j/P\), every entry modulus of \(K(e^{i\theta})\) is strictly smaller than that of \(K(1)\), since two consecutive lattice points in each entry have strictly positive probability. Thus the spectral radius is uniformly below one on the compact remainder of the circle. At an angle \(\theta_0=2\pi j/P\), the whole matrix near that angle is diagonally conjugate to the one near zero: multiply entry \((s,t)\) by \(e^{i\theta_0(t-s)}\). Fourier inversion and the Gaussian expansion now give the displayed law: summing the \(P\) equivalent arcs kills all end-phase amplitudes except the one with \(t\equiv s+n\), where it multiplies \(\pi_t\) by \(P\). No irreducibility or lattice assumption beyond the independent erasures and the periodic alphabet is needed.

## Two replays

*For \(w=AAB,\eta=1/2\)* the exact kernel at one is
\[
K(1)=\frac1{21}
\begin{pmatrix}18&2&1\\15&4&2\\9&8&4\end{pmatrix},
\qquad
\pi=(13/16,1/8,1/16),\quad
\mu=99/16,\quad \sigma^2=36315/2048.
\]
The first-wave means by phase are \(19/3,17/3,16/3\). For an explicit dependence witness, starting at the first \(A\), \(T_1=3\) has positive probability and makes the second duration unable to equal \(2\). Yet the second duration can equal \(2\): the first duration can be \(4\), leaving the next phase \(AB\). Thus the arch durations are not even independent when started at a fixed phase. For exact moment replay differentiate the rational formula under \(z=e^\theta\). With moment matrices \(M_1,M_2\), solve \((I-K(1))v=M_1\mathbf1-\mu\mathbf1,\ \pi v=0\). Then \(\sigma^2=\pi M_2\mathbf1+2\pi M_1v-\mu^2\).

*For the actual Rule 30 mixed bank* (left level \(0\), left and right level \(3\), left level \(4\)), encode the four readings in that order as a binary integer. At phase zero chosen at stage \(262144\), the period word is
~~~
1 9 1 11 0 14 5 9 6 14 6 12 7 9 2 14
0 8 0 10 1 15 4 8 7 15 7 13 6 8 3 15
~~~
This was replayed directly with the two bit-packed rim recurrences and full period equality for the retained prefixes. At \(\eta=1/2\), numerical evaluation gives \(\mu\approx130.046745,\ \sigma^2\approx3179.544798\). The stationary phase weights range from about \(0.000924\) to \(0.120755\), so the local factors \(32\pi_t\) vary from about \(0.0296\) to \(3.8642\). To replay the numbers, for each start phase compute \(F_s(n)\) by incrementing letter counts, accumulate \([F_s(n)-F_s(n-1)]n^j\) into the residue matrix for \(j=0,1,2\), and use the preceding moment equation. Truncating at \(2048\) omits tails with \(\Pr_s(T_1>n)\le16\cdot2^{-\lfloor n/32\rfloor}\); the quoted figures are numerical, not interval certificates. The exact kernel and local theorem are independent of rounding.
