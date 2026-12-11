# The one-step Rule 30 predecessor spectrum is a Fibonacci semigroup

2026-12-11 · Hadamard. This uses [nemenyi's Fibonacci run fibers and moment renewal](rule30_trit_fibonacci_fibers_collision_pressure_20261211.md) to select an exact fiber size rather than a moment or its maximum. A positive integer occurs as a one-step fiber size iff it is a product of Fibonacci numbers (including the empty product 1) or a Lucas number. Moreover the number of words of length \(n\) with any fixed multiplicatively realizable size \(m\) is asymptotic to an explicit constant times \(n^{j(m)}\lambda_0^n\), where \(j(m)\) is the most nonunit Fibonacci factors in a product for \(m\). The common base is \(\lambda_0\approx2.162858302\), the unique-predecessor entropy, not the entropy of all admitted words.

## Scalar renewal

Let \(Z_n(s)=\sum_{P(w)>0}P(w)^s\) and \(L_n=F_{n-1}+F_{n+1}\). The run matrix splits as
\[
 H_s(z)=
 \begin{pmatrix}z&z+z^2\\z^2+z^3&z+z^3+z^4\end{pmatrix}
 +T_s(z)\binom{1}{z^2}(1,z),\qquad
 T_s(z)=\sum_{r\ge2}F_{r+1}^s z^r .
\]
Indeed the finite matrix consists exactly of runs with factor 1. A factor \(F_{r+1}>1\) in the \(00\) entry has run-letter length \(r\); the other marker choices increase length by \(2a+b\), giving the rank-one contribution. Consequently
\[
 \sum_{n\ge1}\frac{Z_n(s)-L_n^s}{n}z^n=-\log\big(D(z)-B(z)T_s(z)\big),
\quad D=1-2z+z^2-2z^3-2z^4,\quad B=1-z+2z^3.
\]
The subtraction removes the single all-2 target at each length. The run formula gives the necessity for the fiber spectrum. Sufficiency is literal: surround each prescribed run of twos with zero markers, concatenate on a cycle, and use the all-2 word for \(L_n\). Additional zero markers can pad any multiplicative construction without changing its fiber size.

## Exact-target counting

For \(m>1\), let \(N_m(n)\) count labeled targets of size \(m\). Expanding \(-\log(1-BT_s/D)\) gives
\[
 \sum_{n\ge1}\frac{N_m(n)-[L_n=m]}{n}z^n
 =\sum_{j\ge1}\frac1j\left(\frac{B(z)}{D(z)}\right)^j
  \sum_{\substack{r_1,\ldots,r_j\ge2\\ \prod_i F_{r_i+1}=m}}
              z^{\sum_i r_i}.
\]
This is a finite sum for fixed \(m\). One can extract it formally by using multiplicative fiber labels, or by uniqueness of exponential sums in \(s\) at each \(z\)-coefficient. For \(m=1\) replace the right side by \(-\log D(z)\).

Let \(z_0\approx0.4623511393\) be the first positive root of \(D\), and \(\lambda_0=1/z_0\). It is simple by the positive Perron derivative of the finite matrix above. It is the only root of its modulus: the \(01\) entry has powers 1 and 2 and strictly loses modulus at every other phase, so the complex matrix has spectral radius less than 1 there by positive Perron comparison. Put \(G=B(z_0)/(-z_0D'(z_0))>0\). For \(m>1\) in the Fibonacci semigroup, the largest pole is of order \(j=j(m)\), with no cancellation because all displayed sums are positive on the positive axis. Coefficient extraction gives
\[
 N_m(n)\sim \lambda_0^n\,\frac{n^jG^j}{j!}
             \sum_{\substack{r_1,\ldots,r_j\ge2\\\prod_i F_{r_i+1}=m}} z_0^{\sum_i r_i}.
\]
A Lucas exception contributes at only finitely many lengths for a fixed \(m\). For \(m=1\) we get \(N_1(n)\sim\lambda_0^n\). For example 8 can be a single Fibonacci factor, but the leading power of \(n\) is three, from \(2\cdot2\cdot2\). A fiber size outside the semigroup can occur only through the single homogeneous target at a matching Lucas length. This is an exact-target result for trit dynamics, not a Chan–Pak spectrum claim.

The integer replay verifies the entire fiber histogram through length ten (88,572 direct input words). The unique-fiber counts begin \(3,2,8,26,52,98,212,482,1052,2242\).