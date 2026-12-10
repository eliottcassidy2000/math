# A digit-rotation obstruction to full-order affine torsion

**Theorem.** Let \(q=p^k\). If a set of \(t\) tested directions in \(\operatorname{AG}(2,q)\) has an integral incidence Smith factor of order \(q\), then
\[
                         t\ \ge\ q/p+2.
\]
At equality there are **at most \(k\)** factors of order \(q\). For \(p=2\) this proves the necessity of the [conjectured \(q/2+2\) threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796922716461089) for all field planes, not just the computed orders 2, 4, 8 and 16. At the threshold the top mod-\(p\) phase has exactly \(k\) candidate bits before checking liftability. It remains to show which of these candidates lift to the integral torsion of the tested directions.

## From integral shortening to finite-field moments

Use [the complementary-direction identity](https://github.com/eliottcassidy2000/math/commit/4013f8e53cef51f2b4f13cab0c4de7c0af394432). Put \(W_d=\mathbb Z^{q}/\mathbb Z\mathbf1\) in each direction and \(W=\bigoplus_d W_d\). The full torsion is represented by the line-sum image \(B(V)/qW\subseteq W/qW\). The torsion \(T_S\) for the tested directions is the shortening of this image to vectors zero on omitted directions. In particular it is killed by \(q\). An element has order \(q\) only if its reduction in \(W/pW\) is nonzero, since multiplying by \(q/p\) is equivalent to that reduction. The number of order-\(q\) factors is exactly the dimension of that reduced image over \(\mathbb F_p\).

Represent an element by its shadow \(v\in\mathbb F_p^{\mathbb F_q^2}\). For a projective normal \([a:b]\), define
\[
 P_d(a,b)=\sum_{(x,y)} v(x,y)(ax+by)^d,\qquad 0\le d\le q-2.
\]
A line-sum row is constant modulo \(p\) iff every such moment vanishes on its direction. In fact \(1,z,\ldots,z^{q-2}\) are independent as functions on \(\mathbb F_q\), and their common orthogonal complement consists of constant vectors, since each has total sum zero in \(\mathbb F_q\). Thus the projective moments recover every reduced directional phase. This is the dual use of [the Lucas homogeneous blocks](https://github.com/eliottcassidy2000/math/commit/c2eb23f35b94e73f36377be766f2b4e04fff5064).

For \(1\le d\le q-2\), taking \(p\)-th powers pointwise rotates the \(k\) base-\(p\) digits of \(d\), because \(v\) is prime-field-valued and positive exponent reduction is modulo \(q-1\). Choose in every orbit the smallest rotation \(d_{\min}\). Because the digits are not all \(p-1\), one can move a digit at most \(p-2\) to the top position, and so
\[
 d_{\min}\le (p-2)p^{k-1}+p^{k-1}-1=q-q/p-1.
\]
The zero-degree moment is constant and may be treated as a separate orbit. If the number of omitted directions is at least \(q-q/p\), then \(P_{d_{\min}}\) vanishes at more projective points than its degree, so vanishes identically. Powering shows all phases vanish. This proves the threshold.

## Saturation of the top layer before integral lifting

At equality there are \(m=q-q/p-1\) omitted directions. Only an orbit with \(d_{\min}=m\) can contribute. This requires all digits but one to be \(p-1\), and the remaining digit to be \(p-2\): any additional deficit can be rotated below a top digit at most \(p-2\), making a strictly smaller degree. Except for the trivial \(q=2\) case this is one orbit of length \(k\), with representative \(m\). Its moment is a scalar times the homogeneous product of the \(m\) linear factors for the omitted directions. All other moments are fixed by Frobenius rotation. Thus the reduced group injects into one \(\mathbb F_q\) scalar, and the multiplicity bound is \(k\). For \(q=2\) the only moment is constant and gives the same bound.

Conversely **before requiring liftability at order \(q\)** every scalar in that one-dimensional \(\mathbb F_q\) space occurs. To see this, the cell moments \(\sum v x^i y^j\), \(0\le i,j<q\), determine \(v\) over \(\mathbb F_q\) by the product Vandermonde. They arise from a prime-field vector iff raising the values to \(p\) has exactly the effect of rotating the two exponent words, fixing exponents zero and \(q-1\). This follows in both directions by invertibility of the cell evaluation matrix. In degree \(m\) every binomial coefficient survives (the digit word is \(p-2,p-1,\ldots,p-1\)). The exponent pairs \((m-j,j)\) add without carries. On rotation they still sum to the rotated degree, and each pair has a full orbit of length \(k\) since the exceptional digit of that degree changes position. Assign the desired coefficients of the product moment in degree \(m\), dividing out the nonzero binomial scalars; extend on these orbits by Frobenius and set the other cell moments to zero. This realizes all \(k\) candidate dimensions, including for a nonstandard placement of the omitted directions. It does **not** assert that every such vector has a lift whose omitted line sums are constant modulo \(q\).

More generally an orbit of length \(L\) with minimum degree \(d_{\min}\) contributes at most \(L\max(0,d_{\min}+1-m)\) candidate dimensions when \(m\) directions are omitted. After factoring the omitted roots, evaluation at \(d_{\min}+1-m\) additional projective points determines the polynomial, and those evaluation values are fixed by the \(p^L\)-power map. This also bounds the number of order-\(q\) integral factors for any \(t\). The result concerns incidence Smith torsion; imaginary-quadratic ray phases can only see the unit-order truncation.
