# Unequal slopes: the marked rigidity test has an exact rational-span proof and a finite precision budget

This extends the [scalar-times-unit rotating rule](https://github.com/eliottcassidy2000/math/blob/91ab2385cbd7b2e00e23d8aef8d3e08dc2a101f0/research/odd_prime_rotating_affine_branches_saturated_transport_span_20261214.md) beyond equal elementary divisors. It also gives a uniform finite losing-digit bound under full marked span, even when no branch is contracting. This is an affine-table test, not a statement about parity-guarded integer Collatz, the Gilbreath wall, or absolute descent.

Let \(p\) be odd, \(M=\mathbb Z_p^d\), \(H(x)=\lambda x\) with \(\lambda=1/2\), and \(F_j(x)=A_jx+c_j\) for finitely many integral matrices invertible over \(\mathbb Q_p\) and \(c_j\in M\). Let \(W\) be the smallest rational subspace containing the \(c_j\) and invariant under the \(A_j^{\pm1}\); write \(L=W\cap M\).

**Exact classification.** If some \(A_j\) is topologically contracting, then every continuous \(C\) commuting with \(H,F_j\) is
\[
 C(x)=x+D(x\bmod L),\quad
 D(\lambda y)=\lambda D(y),\quad D(\bar A_j y)=A_jD(y).
\]
Conversely every continuous \(D\) satisfying these equations commutes. In particular \(W=M\otimes\mathbb Q_p\) implies \(C=\mathrm{id}\). The full-span implication in fact holds with **no** contraction assumption, by the finite-precision argument below.

## Show invariance rationally before saturating

Set \(E=C-\mathrm{id}\). Its *global* period module \(T=\{u:E(x+u)=E(x)\ \forall x\}\) is closed and stable under \(\mathbb Z_p\) multiples. Write \(V=\mathbb Q_p T\). If \(v\in V\) then a sufficiently large \(p\)-multiple of \(v\) belongs to \(T\cap A_jM\). Pull that period back through \(F_j\), canceling \(A_j\) in the two \(E(F_j(x))=A_jE(x)\) equations. Thus \(A_j^{-1}V\subseteq V\); dimension gives equality and therefore forward invariance as well. If \(A_i\) is contracting, for any \(v\in V\cap M\) we have \(A_i^h v\in T\) for large \(h\) because \(T\) contains a full lattice of \(V\). Pull back through \(F_i^h\). This proves \(T=V\cap M\) without any matrix having a scalar-times-unit decomposition.

Choose \(t\) with \(q_j=(1-\lambda^t)c_j\in A_jM\). The conjugate \(H^t F_j H^{-t}\) and the original branch have the same slope and image. Comparing their error equations shows that \(A_j^{-1}q_j\in T\). Since \(1-\lambda^t\ne0\), rational invariance gives \(c_j\in V\). Hence \(W\subseteq V\); with a contracting label this gives \(L\subseteq T\) and the asserted equations. The converse is a substitution: \(c_j\) is zero in \(M/L\).

## A digit budget without requiring that the observer preserve residues

Suppose \(C\) is continuous and both kinds of commutation hold to uniform output precision \(p^K\), meaning the differences lie in \(p^KM\) for every input. Call \(u\in M\) a period to precision \(k\) if \(E(x+u)-E(x)\in p^kM\) for every \(x\). These periods form a closed integral module. Put \(b_j=\min\{b:p^b M\subseteq A_j M\}\), the largest Smith loss for \(A_j\). Let \(o=\operatorname{ord}_{\mathbb F_p^\times}(2)\), \(w=v_p(2^o-1)\). Choose \(t_j>0\) with \(v_p(1-\lambda^{t_j})=\max(w,b_j)\), possible by lifting the exponent. From the same-image comparison we get marked periods
\[
 u_j=(1-\lambda^{t_j})A_j^{-1}c_j
\]
to precision \(K-b_j\). No loss accrues in forming powers of \(H\) for this comparison: the affine operations outside \(E\) are integral, so commutation errors remain in \(p^KM\), including for \(H^{-1}\). There is no evaluation of \(E\) at an approximately known input.

If \(u\) is a period at \(k\le K\), then \(p^{b_j}u\) is as well, and \(A_j^{-1}p^{b_j}u\in M\) is a period at \(k-b_j\) by pulling it back through \(F_j\). Start from the \(u_j\) and choose finitely many such transported vectors spanning \(W\) over \(\mathbb Q_p\); the inverse-invariant span equals the forward-invariant span by finite dimensionality. Each carries the loss of its initial read plus the sum of the \(b_j\) along its word. Let \(S\) be the maximum loss in a chosen spanning list. If \(W=M\otimes\mathbb Q_p\), let \(B\) be the largest Smith exponent of that integral list. Then \(p^BM\) consists of periods at \(K-S\). Set \(\kappa=\max(B,w)\) and choose \(t\) with \(v_p(1-\lambda^t)=\kappa\). Since \((1-\lambda^t)x\in p^BM\), the period read gives \(E(H^t x)\equiv E(x)\pmod{p^{K-S}}\). Commutation gives \(E(H^t x)\equiv\lambda^tE(x)\pmod{p^K}\). Therefore
\[
 C(x)\equiv x\pmod{p^{K-S-\kappa}}\quad(x\in M)
\]
whenever the exponent is positive. The bound is explicit, not claimed optimal. For the signed version compose the given comparison with negation on the output: changing every \(c_j\) to \(-c_j\) then yields the same bound relative to \(-x\).

## Controls and what transfers

- At \(p=3\), take \(A=\begin{pmatrix}0&3\\9&0\end{pmatrix}\) and \(c=e_1\). The slope has distinct elementary divisors and \(A^2=27I\). Here \(b=2,w=1\); one period is a unit multiple of \(3e_2\), and its first transported period is a unit multiple of \(3e_1\). Thus \(S=4,B=1\), giving loss at most five digits. In infinite precision the only signed intertwiner is negation. Looking only at the raw intercept would see just one line.
- Without contraction the period lattice need not saturate in a proper \(W\). For \(F(x,y)=(x+p,y)\), take \(E(x,y)=y\,\mathbf 1_{x\in p\mathbb Z_p}\,e_1\). It gives a continuous commuting map with period module \(p\mathbb Z_pe_1\), not its saturation. This does not contradict full-span rigidity.
- The [marked image-coset proof](https://github.com/eliottcassidy2000/abstract-structures/blob/dd4d0c78b63e7281a56c2301aa364a40006dd462/cards/marked-ray-escape/pascal-seam-two-stage-transition-rigidity.md) supplies the legitimate local translation; the [older curried Euler/Zeckendorf seam](../05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md) motivates first retaining the full boundary response instead of evaluating one scalar. In the rotating Chan–Pak seam the finite shift alone is not this marked contractive representation, and in Gilbreath the actual fold graph comes with switching labels and unsigned heights. Neither problem is reduced to the above classified affine table.
