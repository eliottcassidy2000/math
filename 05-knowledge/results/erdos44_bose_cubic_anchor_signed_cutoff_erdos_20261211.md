# Erdős #44: Signed fourth marks above the Bose cubic anchor

**PROVED (complete fixed-characteristic Bose–Chowla classification at this anchor); general Erdős #44 remains OPEN.**

Fix a prime \(p\) and \(g=p^a d\ge1\) with \(p\nmid d\). An affine Bose–Chowla chart (translation and change of cyclic generator allowed) in characteristic \(p\) that contains \(0,g,3g\) can contain a fixed additional **ordinary signed** exponent \(e\) for arbitrarily large \(q=p^f\) exactly when
\[
\begin{array}{c|l}
p=2 & e=d(2^j-2^a),\ j\ge0\\
p=3 & e=0\ \text{or}\ e=d3^j,\ j\ge0\\
p\ge5 & e=0,g,3g .
\end{array}
\]
All marks in the table are forced in every such chart once \(q+1>g\). For any mark not in the table, there is the explicit necessary condition
\[
 2f\le d(g+2|e|).
\]
For positive \(e\) the sharper \(2f\le d(g+e)\) applies. In particular a signed window of radius growing linearly in \(f\) (at fixed \(g\)) is exact in **every** such chart. For each fixed \(0<\rho<1/2\) and every sufficiently large \(q=p^f\), a choice of chart makes the signed window \([-\lfloor q^\rho\rfloor,\lfloor q^\rho\rfloor]\) exact. In characteristic \(2\) the negative entries are precisely the ancestors of the anchor, not a second free lane.

This is a Bose analogue of the [ordinary Singer tower cutoff](slack_seminar_erdos44_singer_ordinary_mark_tower_bound_20261211.md) and complements the known [trace-one Bose repunit construction](erdos44_trace_one_repunits_exact_bose_prefix_20261211.md). The repunit construction already gives the characteristic-two existence pattern; the new direction here is the converse at a fixed cubic anchor, the three-characteristic signed identity table, and the uniform degree cutoff for *every* anchored chart. The [Singer Lucas classification](slack_seminar_erdos44_singer_cubic_lucas_classification_20261211.md) already handles Singer on the dilation grid by a different recurrence.

## Identify all Laurent identities

Take \(h\) primitive in \(\mathbb F_{q^2}^\times\) and put \(T=h^g\). Since \(\operatorname{ord}(h^g)\ge(q^2-1)/g>q-1\) when \(q+1>g\), \(T\notin\mathbb F_q\). Translate the exponent coordinates to make the anchors \(0,g,3g\); the affine line is then the one through \(1,T\). The condition \(T^3\) on that line is \(1+T+T^2\in\mathbb F_q\), equivalent to \(T+T^q=-1\). With \(A=h,\ B=h^q\), after removing the \(p\)-power from \(g\), this becomes \(A^d+B^d=-1\). Over the algebraic closure this is an integral smooth Fermat curve (for \(d=1\), a line): the affine polynomial in \(A\) is Eisenstein at any simple root of \(B^d+1\), since \(p\nmid d\).

An exponent \(e\), positive or negative, belongs to the affine line exactly when
\[
 (B^e-1)(A^g-1)=(A^e-1)(B^g-1).
\]
If this is an identity on the curve, rotate \(A\) by a \(d\)-th root of unity and subtract. The factor \(B^g-1\) is not identically zero, so \(d\mid e\). Write \(X=A^d,\ Y=-1-X,\ n=e/d,\ P=p^a\). We must classify the equality
\[
 (Y^n-1)(X-1)^P=(X^n-1)(Y-1)^P.
\]

- **Characteristic two:** It simplifies to \((1+X)^{P+n}+X^{P+n}=1\). If \(P+n<0\), there is a pole at \(X=0\); if it is zero, the left side is zero. For positive \(m=P+n\), write \(m=2^v m_0\) with \(m_0\) odd and take the Frobenius root. If \(m_0>1\), the linear coefficient of \((1+X)^{m_0}+X^{m_0}\) is one, so \(m_0=1\). Conversely every \(m=2^v\) works. This gives \(e=d(2^j-2^a)\).
- **Characteristic three:** Since \(Y-1=-(X-1)\) and \(P\) is odd, the test is \(Y^n+X^n=2\). The mark \(n=0\) works and negative \(n\) fails by the pole at zero. For positive \(n\), evaluation at zero requires odd \(n\). Hence the test is \((1+X)^n=1+X^n\), equivalent to \(n=3^j\) by Frobenius removal and the linear coefficient as above.
- **Characteristic at least five:** The case \(n=0\) is immediate. When \(P>1\) and \(p\mid n\), remove the common Frobenius power until either \(P=1\) or \(p\nmid n\). If \(P>1\) and \(p\nmid n\), write the equality as \((X+2)^P(X^n-1)+(X-1)^P(Y^n-1)=0\). The derivative at \(X=-2\) is \(-n(-3)^P\ne0\), for signed \(n\), contradicting identity. It remains to take \(P=1\); negative \(n\) has an uncancelled pole at \(X=0\) because \(Y-1=-2\) there. For positive \(n\), the test is \(S_n(X)=S_n(-1-X)\), where \(S_n=1+\cdots+X^{n-1}\). Leading coefficients require odd \(n\). Besides \(n=1\), clearing denominators and comparing coefficients through degree \(n-1\) requires all interior \(\binom n j=3\bmod p\): the equality becomes \((X+2)X^n+(1-X)(1+X)^n=2X+1\). If \(n<p\) this forces \(n=3\). If \(n\ge p\), Lucas forces every digit below the leading digit to be \(p-1\), since otherwise an interior coefficient vanishes. This contradicts \(n\equiv3\bmod p\). Both \(n=1,3\) are identities for \(P=1\), and restoring Frobenius gives \(n=P,3P\).

## Count exceptions and construct exact charts

For \(e>0\) the test polynomial has total degree at most \(g+e\). For \(e<0\), multiplying by \(A^{|e|}B^{|e|}\) gives degree at most \(g+2|e|\). In each nonidentity case its intersection with the Fermat curve has at most \(d\) times that total degree, by Bézout. The point \((h,h^q)\) has a full orbit of size \(2f\) over \(\mathbb F_p\) because \(h\) is primitive. The coefficients of both equations are over \(\mathbb F_p\), so every point of that orbit is in the intersection. This proves the cutoffs.

There are enough primitive \(h\) satisfying the anchors to reject all accidental entries simultaneously. Let \(G=\mathbb F_{q^2}^\times\), \(M=q^2-1\), and \(L=\{t:\operatorname{Tr}(t)=-1\}\). For nontrivial \(\chi\) on \(G\), \(\lvert\sum_L\chi\rvert\le\sqrt q\): each ratio outside \(\mathbb F_q^\times\) occurs once, by intersection of the two affine lines of distinct directions; no nonidentity ratio in \(\mathbb F_q^\times\) occurs. Expanding the square gives either \(q\) or \(1\). Let \(H=G^g\) and \(\delta=\gcd(g,M)\). A character \(\chi\) nontrivial on the power-map kernel sums to zero over each fiber. Otherwise write \(\chi(h)=\eta(h^g)\) by extending a character of \(H\) to \(G\). Then
\[
 \sum_{h:\,h^g\in L}\chi(h)=\sum_{\lambda\in H^\perp}\sum_{t\in L}(\eta\lambda)(t).
\]
The trivial term occurs once exactly when \(\chi=1\); the other terms have total size at most \(\delta\sqrt q\). The cyclic generator indicator \(\frac{\varphi(M)}{M}\sum_{b\mid M}\frac{\mu(b)}{\varphi(b)}\sum_{\operatorname{ord}\chi=b}\chi(h)\) therefore counts
\[
 \frac{\varphi(M)}{M}\left(q+O(g\,2^{\omega(M)}\sqrt q)\right)=q^{1-o(1)}
\]
primitive choices at fixed \(g\). The elementary inequalities \(M\ge \omega(M)!\) and \(\varphi(M)/M\ge2^{-\omega(M)}\) suffice.

For all nonidentity \(e\) in the signed window of radius \(q^\rho\), the total number of excluded pairs is \(O_g(q^{2\rho})\), smaller than the primitive pool. The chosen affine line through \(1,h^g\) does not pass through zero. Such lines yield the usual size-\(q\) modular Sidon sets: the same different-direction/parallel-line intersection argument implies no nonidentity ratio repeats. Thus finite subsets of any translated pattern in the table have near-optimal extensions as in [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44), taking integer representatives and discarding any undesired entries in the fixed initial interval. The general finite-seed problem is untouched by a nonidentity result in this chart.

## Finite check

A direct Pascal recurrence verified \(S_n(X)=S_n(-1-X)\) versus the indicated positive identities for \(3\le n\le512\) and all fifteen primes up to 47 (7,650 tests); the coefficient of \(X^j\) in the reflected sum is \(\sum_{\ell=j}^{n-1}(-1)^\ell\binom{\ell}{j}\). A separate exact Laurent-polynomial replay compared coefficient arrays after clearing denominators for primes 2 through 19, all powers \(P\le128\) of the chosen prime (including 1), and \(-96\le n\le96\): all 5,597 tests matched. For \(n<0\), multiply the left test by \(X^{|n|}\) and the right test by \(Y^{|n|}\), using the respective numerators \(1-Y^{|n|}\) and \(1-X^{|n|}\). This checks the reduced one-variable identity, not the primitive existence or finite-field degree bounds.
