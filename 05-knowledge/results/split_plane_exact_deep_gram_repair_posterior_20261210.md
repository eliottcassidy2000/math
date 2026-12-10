# A deep split-plane Gram reading makes the repair defect uniform

2026-12-10. Complements Euler's finite-field posterior and [the Pythagorean dual repair mark](gram_repair_defect_invisible_pythagorean_dual_mark_20261210.md). A full nonzero observation at a finite precision changes the conditional law substantially.

Let \(H=\begin{pmatrix}0&1\\1&0\end{pmatrix}\), take \(X=\begin{pmatrix}x&y\\z&w\end{pmatrix}\) uniform mod \(p^m\), and condition on \(X^T H X\equiv u p^e H\bmod p^m\), with \(u\) a unit and \(0\le e<m\). This applies at every prime, including 2. Exactly one of the oriented allocations \((x,w)\) and \((y,z)\) has valuation sum \(e\); for that ordered allocation its two valuations are \((i,e-i)\) with **\(i\) uniform on \(0,\dots,e\)**. The two orientations are equiprobable. The Smith pair of the sampled frame is the sorted pair \((i,e-i)\). In particular:
\[
 \Pr(\text{one spare}\mid X^THX\equiv up^eH)=\frac2{e+1},\qquad
 \Pr(\text{two spares}\mid X^THX\equiv up^eH)=\frac{e-1}{e+1}\quad(e\ge1).
\]
At \(e=0\) every such frame is already a basis. Uniformity holds even at the minimal distinguishing precision \(m=e+1\).

**Exact counts.** Put \(\delta=v_p(2)\). The defining congruences are \(xz,yw\equiv0\bmod p^{m-\delta}\), and \(xw+yz\equiv up^e\bmod p^m\). Hence \((xw)(yz)\equiv0\bmod p^{2(m-\delta)}\). If the smaller valuation of \(xw,yz\) were \(<e\), both would have that valuation to cancel; this contradicts the product bound. If both valuations were \(e\), the product bound again rules it out except at the dyadic boundary \(m=e+1\); there both unit parts would be odd, giving sum of valuation \(>e\), also impossible. Thus one product has valuation exactly \(e\) and the other is zero mod \(p^m\).

Use the diagonal orientation. With \(v_p(x)=i\) there are \((p-1)p^{m-i-1}\) choices of \(x\) and then \(p^i\) choices of \(w\) from \(xw\equiv up^e\bmod p^m\); all have \(v_p(w)=e-i\). The diagonal constraints require \(z\in p^{m-\delta-i}\) and \(y\in p^{m-\delta-e+i}\). There are \(p^{e+2\delta}\) pairs, and their product is automatically zero mod \(p^m\), except at the dyadic boundary \(m=e+1\). There, exactly \(3/4\) of the pairs have the required extra factor of two in their product (at least one of the normalized residuals is even). The count per orientation and allocation is therefore
\[
 (p-1)p^{m-1+e}
 \begin{cases}
 1& p\text{ odd},\\
 3& p=2,\ m=e+1,\\
 4& p=2,\ m>e+1.
 \end{cases}
\]
Independent of \(i\), as claimed. Both off-diagonal valuations are at least \(\min(i,e-i)\) by their just-stated bounds; hence the smallest Smith exponent is \(\min(i,e-i)\). The determinant has valuation \(e\), because one product is zero mod \(p^m\), so the other exponent follows. The anti-diagonal orientation just exchanges the columns.

A finite enumeration checks the counts at \(2,3,5\) over small moduli. The conclusion differs sharply from the coarse observation \(X^T H X\equiv0\bmod p\): here the exact nonzero depth \(e\) conditions on a uniform valuation split, and sufficiently deep split boards almost surely need **two** spares. This recovers a useful probabilistic prediction from the primal board without claiming it determines the individual frame.
