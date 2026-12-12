# A quadratic carry census for the decimal 6/7 problem

The [first-moment test](https://github.com/eliottcassidy2000/each-problem/commit/81f37255f754adf106798493c589400b75471d4a) folds the fractional parts of \(9\cdot10^j x\) to distances
\[
 d_j=\|9\cdot10^j x\|\in[0,1/2].
\]
The first and second moments are **not independent** on a 6/7 tail: their ratio is exactly forced asymptotically. More generally the difference is a nonnegative local census of carry escapes, for **every real \(x\)**.

## The local identity and its sign

Always \(d_{j+1}=\|10d_j\|\). Write \(u=10d_j\), \(y=d_{j+1}\). Then
\[
 R_j=(100d_j^2-10d_j)-(d_{j+1}^2-d_{j+1})
     =u(u-1)-y(y-1)\ge0 .
\]
For \(0\le u\le1\), either \(y=u\) or \(y=1-u\), giving equality. For \(u>1\) the first product is positive and the second nonpositive. Hence \(R_j=0\) iff \(d_j\le1/10\). In particular, \(R_j>0\) is not an ambiguous signed cancellation. It records a decimal carry that leaves the two extreme branches of the nearest-integer map.

For any interval of \(L\) consecutive readings,
\[
 \frac1L\sum_{j=a}^{a+L-1}R_j
 =
 99\frac1L\sum_{j=a}^{a+L-1}d_j^2
 -9\frac1L\sum_{j=a}^{a+L-1}d_j
 +(d_a^2-d_a-d_{a+L}^2+d_{a+L})/L .
\]
An eventual 6/7 tail forces the carry census to vanish in every late window. Consequently its second moment equals \(1/11\) of the first moment, up to a bounded endpoint term divided by \(L\). Combined with the sharp first moment \(\le1/11+O(1/L)\), this gives the sharp second moment \(\le1/121+O(1/L)\), again attained by alternation. A strict positive asymptotic lower bound on the displayed second-minus-first contrast along any growing late windows would refute the 6/7 tail and force a positive fraction of escapes along those windows. No such bound for \(\pi\) follows from this identity alone.

## What the scalar forgot: a precise nine-chart atlas

For irrational \(x\), eventual vanishing of every \(R_j\) is equivalent to **some** adjacent digit pair eventually containing all the digits of \(x\). To recover the actual pair, write a tail as \(x_j=(J_j+z_j)/9\), with \(x_j=\{10^j x\}\), \(z_j=\{9x_j\}\), \(J_j=\lfloor9x_j\rfloor\in\{0,\ldots,8\}\). If every late \(R_j=0\), then \(z_j\in[0,0.1)\cup(0.9,1)\); the endpoints cannot occur for an irrational. The late digits of \(9x\) are thus 0 or 9. Since \(10\equiv1\bmod9\) and these digits vanish mod 9, \(J_{j+1}=J_j\) on that tail. If the stable address is \(J\), then \(x_j=J/9+\sum b_i10^{-i}\) with \(b_i\in\{0,1\}\), i.e. its digits are \(J,J+1\) without carries. Conversely any such pair gives eventual zero residual. The target pair 6/7 is exactly address \(J=6\).

Thus a single nonnegative scalar detects spread beyond **every** adjacent pair, while one extra integer chart mark recovers which exceptional pair when the scalar stays zero. This is an exact finite-state bridge from the 998001-style carry register to the folded geometric probe.