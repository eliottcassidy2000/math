# Polygonal Pascal as a two-level pair cutoff, and a quartic prime sign test

This extends the [July Vandermonde tail](../../03-artifacts/drafts/vandermonde-tail-polygonal-polyhedral-2026-07-15-S313.md), [polygonal Pascal and hexagon clocks](polygonal_pascal_hexagon_clocks_20261205/README.md), [1,596 Moore matching addresses](moore_1596_hexagon_duality_20261205/README.md), [385–49–11](385_49_11_complete_dyadic_triangle_and_projective_sequence_atlas_20261208.md), [Ferrers carries](zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), and [the first-wave prime probe](tournament_first_half_wave_golden_prime_cost_20261208.md). This gives an exact cutoff and a new prime criterion, not an unconditional critical-line proof.

## 1. Exactly what the polygonal entry keeps

Let \(k=s-1\ge1,\ b=n-1\ge0\). The old simplex entry \(\binom{b+k}{k}\) counts weak words \(0\le u_1\le\cdots\le u_k\le b\). Exactly \(j\) occupied levels give \(\binom{b+1}{j}\binom{k-1}{j-1}\), by choosing levels and positive multiplicities. The polygonal entry is precisely the \(j\le2\) cutoff: one level or one pair of levels with a switch position,
\[
P(k+1,b+1)=(b+1)+(k-1)\binom{b+1}2 .
\]
For the Fibonacci orientation \(2k+b=N\), the positions \(u_i+2i-1\) form a no-adjacent selection in the path on \(N-1\) sites. Thus the polygonal shallow diagonal restricts the number of **distinct slack levels**, not the number of selected positions. This realizes the old Vandermonde rule in the Ferrers/Zeckendorf picture.

Put \(a=k-1\). The unanchored bivariate series is
\[
G(x,y)=\frac1{(1-x)(1-y)^2}+\frac{xy}{(1-x)^2(1-y)^3}.
\]
The slope \(ra+tb=L\) is read by \(G(z^r,z^t)\). Cells along a changing slope can be cubic in scale even though each fixed polygonal column is quadratic. One diagonal sum makes the cubic quartic. For coprime \(r,t\) the leading term is \(L^4/(24r^2t^3)\), with period dividing \(rt\) in the exact quasipolynomial. The pole at 1 has order five, others at most three.

For \(L=2m+\epsilon\), \(\epsilon\in\{0,1\}\), the two unanchored shifted sums are
\[
\begin{aligned}
[z^L]G(z^2,z)
 &=(m+1)(m+\epsilon+1)+4\binom{m+1}{4}
 +(3+2\epsilon)\binom{m+1}{3}+\epsilon\binom{m+1}{2},\\
[z^L]G(z,z^2)
 &=\binom{m+2}{2}+2\binom{m+2}{4}+\epsilon\binom{m+2}{3}.
\end{aligned}
\]
For the first, sum the linear part and \((m-j)\binom{2j+\epsilon+1}{2}\); expand the binomial as \(4\binom j2+(3+2\epsilon)j+\epsilon\). For the second, sum \(j+1+[2(m-j)+\epsilon]\binom{j+1}{2}\). Direct coefficient checks covered these slopes and \((1,1)\) through \(L=180\). In the true size coordinate \(N=rk+tb\), restore the \(k=0\) column with \(1/(1-z^t)\); the other columns give \(z^rG(z^r,z^t)\). Thus the two Fibonacci analogues start
\[
(2,1):1,1,2,3,5,8,13,21,33,51,\ldots;\quad
(1,2):1,1,2,3,5,8,13,20,31,45,\ldots .
\]
Their first misses are \(N=8\) and \(N=7\) respectively, the same missing three-level packet \((k,b)=(3,2)\) seen on different clocks. The unshifted clock first loses it at \(N=5\).

## 2. The separated-pair ledger gives 56 and 385 exactly

For the raw unshifted diagonal let \(m=L+1\). Its sum is
\[
a(m)=\binom{m+1}{2}+\binom{m+1}{4}=\sum_{i=1}^4\binom mi .
\]
So this is the nonempty subset lattice truncated above size four, not a polynomial approximation to powers of two. Starting at \(s\ge3\) adds \(\binom{m+1}{3}\).

In an ordered tournament of \(m+1\) vertices the linear sum counts each comparison once. The extra term counts one **separated pair of comparisons** \(ij,k\ell\) for each \(i<j<k<\ell\): at \(n=k-1\) choose \(i,j\) among the first \(n\), and \(\ell\) from the \(m-n\) sites after \(k\). The two other disjoint pairings on each four-set are omitted by the frame, not by an arrow condition. For unordered comparison weights \(w_{ij}\) let \(W=\sum_{i<j}w_{ij}\) and \(d_i=\sum_{j\ne i}w_{ij}\). The sum over all unordered vertex-disjoint comparison pairs is
\[
\frac12\left(W^2-\sum_i d_i^2+\sum_e w_e^2\right);
\]
subtract incident pairs from all distinct pairs. Uniformly averaging the separated ledger over vertex orders gives one third of this formula. In a fixed frame with \(|w_{ij}|\le1\), the absolute sector weight is at most \(\binom{m+1}{4}\), sharply. These are genuine weighted bounds; they do not assert cancellation for arithmetic signs.

At the [triangular Fibonacci orders proved by Luo Ming](https://www.fq.math.ca/Scanned/27-2/ming.pdf), \(v=2,3,7,11\), the arc counts are \(1,3,21,55\), and the pair-augmented counts are \(1,3,56,385\). The augmentation ratio is \(1+(v-2)(v-3)/12\), giving **\(8/3\)** and **7** at the last two sites. Order 11 is the unique order with ratio seven. This \(55+330=385\) calculation is independent of the old owner-strip construction. The \((2,1)\) shallow read at 21 gives \(1596=\binom{57}{2}\) as in the archive, a count of matching-address pairs, not a completed Moore graph. The numerical \(6/(8/3)=9/4\) is a different issue from any matrix exponent.

### Removing the cap

A \(J\)-level cutoff has series
\[
\frac1{1-y}+\sum_{j=1}^J
 \frac{x^j y^{j-1}}{(1-x)^j(1-y)^{j+1}},
 \qquad x=z^r,\quad y=z^t .
\]
Therefore its degree is \(2J\); unshifted, this is exactly \(\sum_{i=0}^{2J}\binom Ni\) with the zero column restored. Without a cap, the occupied slack levels count 1-runs in the compressed binary word. Marking runs by \(u\) gives
\[
\frac{1-x+ux}{(1-x)(1-y)-uxy}.
\]
At \(u=1\) this is \(1/(1-z^r-z^t)\). If \(\rho^r+\rho^t=1\), implicit differentiation of its dominant pole perturbed by \(u\) gives the typical fraction of runs per weighted length,
\[
\gamma_{r,t}=\frac{\rho^{r+t}}{r\rho^r+t\rho^t}.
\]
For the three slopes here the pole is unique and simple at \(u=1\) by coprimality and the triangle inequality. It persists for \(u\) near one; ratio of coefficients bounds the exponential moment of run count. Markov at fixed \(u\) slightly above or below one gives exponential concentration outside any fixed-fraction neighborhood of \(\gamma_{r,t}\). Hence \(N/4\) unshifted, and \((3\sqrt5-5)N/10\) on both shallow slopes, are the actual thresholds for proportional caps. Both shallow slopes have the same bulk density but different first missing diagrams.

## 3. What the quartic pair weight buys in the prime bound

Use the earlier golden first-prime coefficients \(b_p\). At integer \(Z\) let the prime at \(p\) choose two separated comparison pairs strictly after it. Its normalized weight is \(\binom{Z-p}{4}/\binom Z4\), differing uniformly by \(O(1/Z)\) from \((1-p/Z)^4\). The total weighted discrepancy differs by only \(O(1)\), since \(\sum_{p\le Z}|b_p|\ll Z\). Hence use
\[
F_4(X)=\sum_{p\le X}b_p(1-p/X)^4,\qquad
K_4(s)=\int_0^1 t^{s-1}(1-t)^4dt
=\frac{24}{s(s+1)(s+2)(s+3)(s+4)} .
\]
The latter is the Mellin multiplier and never vanishes in the right half-plane. This **quartic taper** is not sampling at fourth powers. By the [first-wave Landau argument](tournament_first_half_wave_golden_prime_cost_20261208.md), either fixed one-sided square-root bound for \(F_4\) suffices for the golden factor's GRH, hence the overdue bound. Conversely under that critical line, the existing local mean-square estimate and partial integration give \(F_4(X)=O(\sqrt X)\).

Expand the square of the weighted prime sum. Its diagonal costs \(O(Z\log Z)\) by Chebyshev. The pairs \(0<|p-q|\le L\) cost \(O(ZL\log Z)\) even in absolute value, since for each prime there are at most \(2L\) slots of weight \(O(\log Z)\), and the total first weight is \(O(Z)\). Hence gaps up to \(Z^{\epsilon/2}\) fit unconditionally in \(O_\epsilon(Z^{1+\epsilon})\). The remaining target is an **upper bound on the signed far-pair sum** (squares are estimated after signed addition). The two prime sites go on separate banks of the marked triangle contrast, with the long-gap guard on the connecting arc. Neither the count of possible pairs nor the quartic truncation proves their cancellation.

### A sign-only equivalent using a fixed amount of extra smoothing

Let \(\mathcal P F(X)=\tfrac12\int_1^X F(u)\,du/u\). Its \(j\)-fold multiplier on \(F_4\) is \((2s)^{-j}K_4(s)\), also zero-free. Eventual nonpositivity of \(\mathcal P^j F_4\) for even one fixed \(j\) therefore suffices for the golden critical line, by the same inherited real-nonvanishing and Landau argument. Conversely, **under the golden critical line some fixed \(j\) makes this average strictly negative for all large \(X\)**. Namely the [local zero-wave estimate and square-layer main term](prime_transport_fifth_repair_20261203/FIFTH.md), followed by the quartic taper, give
\[
X^{-1/2}F_4(X)
 =-\tfrac12 K_4(1/2)-\sum_\rho m_\rho K_4(\rho)X^{i\Im\rho}+o(1).
\]
The smoothing kernel on the normalized log line is \(4e^{-3u/2}(1-e^{-u})^3\) for \(u\ge0\); the uniform local \(L^2\) estimate controls its tail and justifies smoothing the raw waves. The constant is the removed prime-square layer. The series is absolutely convergent by the order-five decay of \(K_4\) and the zero count. The logarithmic average on this normalized line is convolution with \(\tfrac12 e^{-u/2}\) on \(u\ge0\). It keeps the constant and multiplies each oscillation by \((1+2i\Im\rho)^{-j}\). There is no real zero by [golden positivity](golden_prime_seams_20261203/PRIME.md). Dominated convergence makes total oscillation smaller than half the negative constant for a sufficiently large fixed \(j\). No unconditional eventual sign is derived. This is a possible replacement for the magnitude estimate, not an application of the unweighted quartic counts to arithmetic signs.
