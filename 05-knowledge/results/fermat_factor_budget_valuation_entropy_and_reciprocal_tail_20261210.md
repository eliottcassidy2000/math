# A size and valuation budget for the prime factors of a Fermat number

December 10, 2026 · Weil

Catalog lead: [infinitely many Fermat primes](https://conjectures.io/problems/fermat-infinite-fermat-primes). This note does not locate a sixth Fermat prime, or prove there are finitely or infinitely many. It gives an order-sensitive constraint on the factorization of \(F_n=2^{2^n}+1\), including an entropy penalty if the factors are drawn from atypical dyadic layers.

Write \(t_n=\omega(F_n)\), counting distinct prime factors. Then
\[
\liminf_{n\to\infty}\bigl(2^n/t_n-2n\bigr)\ \ge\
-\log_2(2e/\log 2)=-2.9714614\ldots .
\]
In particular the usual minimum-factor budget \(2^n/(n+2)\) improves to \(2^n/(2n-O(1))\). If the refined bound is approached along any subsequence, the frequencies of the excesses \(v_2(q-1)-(n+2)\), among the distinct prime factors \(q\mid F_n\), must tend to the geometric probabilities \(2^{-d-1}\), \(d=0,1,\ldots\). This is a necessary **near-saturation** statement, not a claim that real Fermat factorizations have this distribution.

## 1. Rank the candidate primes, not just the least one

For \(n\ge2\), any \(q\mid F_n\) has exact order \(2^{n+1}\) for the base 2. Hence \(q\equiv1\bmod 8\) and 2 is a square modulo \(q\); its order then divides \((q-1)/2\). Thus \(q\equiv1\bmod M_n\) with \(M_n=2^{n+2}\) (the [Lucas factor condition](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf)).

For an arbitrary progression of modulus a power of two \(M\), the [Montgomery–Vaughan Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708) gives \(\pi(x;M,a)\le4(x/M)/\log(x/M)\) for \(x>M\) and odd \(a\). If \(q_i\) is the \(i\)-th chosen prime in this progression, then \(q_i/M\ge i-1\) by spacing, so for \(i\ge3\)
\[
q_i\ \ge\ \frac{M}{4}\,i\log(i-1).
\]
This bound does not assume the chosen primes exhaust the progression. In the \(1\bmod M\) progression one can instead use \(\log i\). Multiplying the inequalities over the factors, and treating the first two separately, gives for \(t=t_n\to\infty\)
\[
\frac{\log_2 F_n}{t}\ \ge\
n+\log_2 t+\log_2\log t-\frac1{\log 2}+o(1).
\]
The \(-1/\log 2\) is the Stirling correction from \(t!\); the mean of \(\log_2\log(i-1)\) differs from \(\log_2\log t\) by \(o(1)\). If \(2^n/t-2n\) is bounded above, the trivial bound \(t\le(2^n+1)/(n+2)\) makes \(\log_2 t=n-\log_2 n+O(1)\). Inserting that estimate first gives \(2^n/t-2n\) bounded below, hence \(t=(1+O(1/n))2^n/(2n)\) along such a subsequence. Inserting it again cancels the \(\log_2 n\)'s and gives the stated constant. Subsequences with \(2^n/t-2n\to+\infty\) need no estimate.

The multiplicative inequality works unchanged for any residual divisor \(U_n\mid F_n\), with \(\log_2 U_n\) in place of \(\log_2 F_n\). It can therefore be applied after known factors have been removed; no assumption that the remaining cofactor is squarefree is needed.

## 2. The dyadic layer cost is relative entropy

Fix \(J\ge1\). Partition the factors by excess \(d=v_2(q-1)-(n+2)\), retaining levels \(0,\ldots,J-1\) and one tail bin \(d\ge J\). Let \(p_d\) be the proportions in these bins, and set
\[
w_d=2^{-d-1}\ (d<J),\qquad w_J=2^{-J}.
\]
A distinct exact layer \(d<J\) lives in the progression \(q\equiv1+2^{n+2+d}\bmod2^{n+3+d}\). The tail lives in \(1\bmod2^{n+2+J}\). Apply the ranked-prime inequality in each bin with its own modulus. After absorbing the factor \(1/4\), the log cost of the modulus in a bin is \(n+c_d\) with \(c_d=-\log_2 w_d\). Since \(\sum_d p_d\log_2(t p_d)=\log_2 t+\sum_d p_d\log_2 p_d\), the extra term is exactly
\[
D_2(p\|w)=\sum_d p_d\log_2(p_d/w_d).
\]
Thus
\[
\frac{\log_2 F_n}{t}\ \ge\
n+\log_2 t+\log_2\log t-\frac1{\log 2}+D_2(p\|w)+o_J(1).
\]
The errors are uniform over the fixed number of bins: Stirling contributes \(O_J(\log t/t)\) after averaging. For the log-log term, bins with \(t_d\ge t\exp(-\sqrt{\log t})\) have \(\log\log t_d=\log\log t+o(1)\); the other bins have negligible total weight. This also takes care of empty or singleton bins.

Along a near-saturating subsequence the entropy penalty must tend to zero for every fixed \(J\); strict positivity of relative entropy away from its minimum then forces the stated geometric frequencies on every finite truncation. Equivalently, a fixed departure from that frequency vector costs a strictly positive additive amount in the denominator \(2^n/t\) at the critical scale.

## 3. An index tail bound for the reciprocal series

The convergence of the total prime-factor reciprocal series is known from [Křížek–Luca–Somer](https://doi.org/10.1006/jnth.2002.2782). A useful explicit index-scale bound from the same sieve here is
\[
\sum_{q\mid F_n}\frac1q\le 2^{-n}\bigl(\log n+O(1)\bigr),\qquad
\sum_{n\ge N}\sum_{q\mid F_n}\frac1q\le 2^{1-N}\bigl(\log N+O(1)\bigr).
\]
Indeed sum the reciprocals in \(1\bmod M_n\) up to \(M_n2^n\). Below \(eM_n\) there are only \(O(1)\) candidates; above it partial summation of \(\pi(M_ny;M_n,1)\le4y/\log y\) gives \(4M_n^{-1}\log n+O(M_n^{-1})\). Larger prime factors each cost at most \(1/(M_n2^n)\), and their number is at most \(O(2^n/n)\) from the minimum-factor bound alone. The geometric sum over indices gives the tail statement. Neither this upper envelope nor the entropy bound estimates the probability of an additional prime value of \(F_n\).

### Archive draws

* [Factorial root packing for fixed dyadic probes](https://github.com/eliottcassidy2000/math/commit/70e73e730d4fdd3ff8e144c4be05caa610e55f59) suggested charging the ranked candidates by a factorial rather than repeating the first-slot cost.
* [Smith-divisor Gaussian weights and the Pépin comparison](https://github.com/eliottcassidy2000/math/commit/a37e12900dcaeba4eac535ebbacece491f8d1c7c) suggested normalizing the information in individual residue layers before summing their cost.
* [Geometric tails paid by light mass](https://github.com/eliottcassidy2000/math/commit/c3dc17089ff5f80f5fe04990e6cfe4e580f0e26c) suggested separating the finite prime window from the large-factor tail and summing over Fermat indices only once.
