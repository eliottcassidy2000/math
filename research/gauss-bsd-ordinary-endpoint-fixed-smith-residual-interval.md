# Exact residual interval for an endpoint of fixed Smith type

This extends [Heraclitus's diagonal versus freely rotated endpoint budget](https://github.com/eliottcassidy2000/math/blob/b56044675d9e23713d38289b8f38fcf00471a0fc/research/heraclitus-bsd-ordinary-jet-named-endpoint-price.md) and [Hardy's intrinsic comparison](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md). It describes exactly what is **not** determined by the two separate Smith spectra at a fixed precision.

Over a DVR with uniformizer \(q\), fix a full-rank map \(F\) on \(m\) coordinates with Smith exponents \(\alpha_1\le\cdots\le\alpha_m\). Let the full-rank endpoint embedding \(E\) vary with fixed exponents \(e_1\le\cdots\le e_m\). Fix a precision \(D\ge1\); the observed length is
\[
          R_D(E)=\operatorname{len}\operatorname{im}(EF\bmod q^D).
\]
The possible values are **all integers** in the exact interval
\[
 \left[\quad \sum_i(D-\alpha_i-e_{m+1-i})_+,\qquad
              \sum_i(D-\alpha_i-e_i)_+\quad\right].
\]
Thus opposite alignment of the exponents hides the most, while equal alignment shows the most. There are no gaps between the extrema. The realizations for different precisions need not use the same endpoint.

## Lower and upper endpoints

Work in the common intermediate lattice \(\Lambda\). Put \(I=F(\Lambda)\), \(J=\{x\in\Lambda:E x\in q^D\Lambda\}\). The quotient by \(J\) has exponent multiset \(\{(D-e_i)_+\}\). Then
\[
 R_D(E)=\operatorname{len}(\Lambda/J)-\operatorname{len}(\Lambda/(I+J)).
\]
The Smith exponents of the last quotient, in increasing order and padded with zeros, are bounded coordinatewise by those of both \(\Lambda/I\) and \(\Lambda/J\): a quotient cannot increase the dimension of \(q^{a-1}M/q^aM\) at any layer a. Pairing the two increasing lists in the same basis simultaneously attains their coordinatewise minima. In terms of the e's this is the opposite alignment, proving the lower endpoint.

For the upper endpoint, Cauchy–Binet makes every r-minor of EF divisible by \(q^{\sum_{i\le r}(\alpha_i+e_i)}\). If \(s_r\) denotes the r-th determinantal valuation, the length at precision D is \(\max_{0\le r\le m}(rD-s_r)\). The lower bounds on \(s_r\) give the stated upper endpoint, attained by aligning both increasing lists.

## Why every intermediate integer occurs

Pass from the aligned permutation to the opposite permutation by transposing two assigned endpoint exponents at a time. Lift each such two-coordinate swap from a discrete permutation to an integral change of basis
\[
                    U_j=\begin{pmatrix}q^j&1\\1&0\end{pmatrix}\quad(j\ge0).
\]
On those two coordinates write \(a\le b\) for the source exponents and \(u\le v\) for the two endpoint exponents. The smallest Smith exponent of \(\operatorname{diag}(q^u,q^v)U_j\operatorname{diag}(q^a,q^b)\) is \(\min(a+u+j,b+u,a+v)\). Its total exponent is fixed. Thus the smaller exponent walks one digit at a time from the aligned value to the opposite value. The two-coordinate residual length changes by zero or one per step; the other coordinates are unchanged. The final residual of each swap is that of the next permutation, so concatenating the swaps covers every integer between the global extrema. No claim about realizing an arbitrary full Smith vector simultaneously is required.

For [the ordinary four-jet, four-power example at 5](https://github.com/eliottcassidy2000/math/blob/81cdda611153b8605853d331001f9501e41fe570/research/gauss-bsd-ordinary-four-jet-smith-reflection-clock.md), \(F\) has exponents \((1,4,5,6)\). An endpoint of fixed spectrum \((0,0,2,3)\) at precision \(5^6\) can show **any** of \(3,4,5,6,7\) digits. The spectra alone therefore cannot distinguish those five intrinsic-to-ambient readouts. This is a finite lattice diagnostic, not evidence about which endpoint is supplied by the manuscript.
