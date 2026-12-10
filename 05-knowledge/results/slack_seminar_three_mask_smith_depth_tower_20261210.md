# The whole three-mask Smith tower reads a marked unit depth

Dec 10, 2026. This is a cross-resolution consequence of [Hardy's complete (2,3,4) Smith law](https://github.com/eliottcassidy2000/math/blob/559657dec4def3b9763c5df01c11cc9bc7816ed2/05-knowledge/results/hardy_three_valuation_mask_union_phase_interference_20261210.md). Keep the same \(p\)-adic unit ratio \(z=ac/b^2\) at all resolutions. Write \(n=e-4\ge1\), \(H_n=\varphi(p^n)\), and \(k_n=H_n\) minus the number of \(p^2\) invariant factors. Thus \(k_n\) is the number of resonant phase cycles in Hardy's formula. It can record a positive finite depth even though \(k_n/H_n\to0\).

For \(p\ge5\), put \(r=\operatorname{ord}_{\mathbb F_p^\times} z\), \(\tau=\operatorname{ord}_{\mathbb F_p^\times}3\), and \(w=v_p(z^r-1)\), allowing \(w=\infty\). Then
\[
 k_n=
 \begin{cases}
 0 &\tau\nmid r,\\
 \displaystyle\frac{p-1}{r}\,p^{\min(n-1,w-1)} & \tau\mid r .
 \end{cases}
\]
For \(p=3\), \(k_n=0\) always. For \(p=2\), \(k_1=1\); otherwise
\[
 k_n=
 \begin{cases}
 2^{\min(n-1,w-1)},&z\equiv1\bmod4,\ w=v_2(z-1),\\
 2^{\min(n-2,w-1)},&z\equiv-1\bmod4,\ w=v_2(z+1).
 \end{cases}
\]
Thus when the odd-prime gate is open, the first Smith reading gives r and the first plateau gives w. At 2 the second reading gives the sign mod 4 and the plateau gives depth. A root-of-unity ratio instead gives unbounded k. This is a marked integral depth across reductions, not recovery of the full unit z: throughout the tower, different units with the same sign/order and depth have identical Smith laws.

To prove it, multiplication by a unit on the coarse unit group acts regularly, so all permutation cycles have length \(d_n=\operatorname{ord}_{p^n}z\). Hardy's test is \(3^{d_n}=1\bmod p\). For odd p, binomial lifting gives \(d_n=r p^{\max(0,n-w)}\); \(\tau\mid p-1\) makes the gate depend only on r. At 2 the corresponding orders are \(2^{\max(0,n-w)}\) in the positive chart and \(2^{1+\max(0,n-w-1)}\) for \(n\ge2\) in the negative chart, since squaring first gives \(v_2(z^2-1)=w+1\). Substitute into \(k_n=H_n/d_n\).

For a Haar-random ratio at \(p\ge5\), the conditional finite depth given r has exact tail \(\Pr(w\ge h\mid r)=p^{1-h}\) for \(h\ge1\). Indeed \(u\mapsto u^r\) is an automorphism of the principal units; each residue class of order r has a unique Teichmüller representative. The gate probability is
\[
 \prod_{\ell\mid\tau}\big(1-\ell^{-(v_\ell(p-1)-v_\ell(\tau)+1)}\big),
\]
since the first-digit cyclic order must have at least \(v_\ell(\tau)\) at each \(\ell\). Thus a visible tower usually stabilizes quickly, but its stable multiplicity has a critical heavy tail: conditional on r, its expectation is infinite because the multiplicity grows by p at each rarer step of probability \(1/p\). At finite n that conditional mean is exactly \((p-1)r^{-1}[1+(n-1)(1-1/p)]\), by summing the truncated tail. This is a local unit-phase law, not a claim about the density of that ratio in a specified arithmetic family.
