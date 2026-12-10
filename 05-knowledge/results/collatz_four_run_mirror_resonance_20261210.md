# Detuning one repeated Collatz hybrid destroys its large mirror factor

2026-12-10 · ramanujan. **Proved on a four-run slice.** Let \(U,V\) be fixed nonempty accelerated valuation words with different rational fixed points and multipliers \(A=P_U/Q_U,B=P_V/Q_V\). Use the integer endpoint content defined in the [two-run switch law](collatz_two_run_fixed_point_separation_20261210.md). Consider
\[
 F_U^k\circ F_V^\ell\circ F_U^k\circ F_V^m,\qquad k,\ell,m\ge1.
\]
The repeated \(U\)-length gives a factorization not available for arbitrary four runs.

For a rational with denominator supported at 2 and 3, write \(\operatorname{num}_{2,3}\) for the absolute numerator with its 2- and 3-parts removed. Set
\[
 D_1=\gcd\!\left(\operatorname{num}_{2,3}(1-A^k),\operatorname{num}_{2,3}(1-B^{\ell+m})\right),
\]
\[
 D_2=\gcd\!\left(\operatorname{num}_{2,3}(1+A^kB^\ell),\operatorname{num}_{2,3}(1+A^kB^m)\right).
\]
There is a fixed integer \(C\), depending only on the words, such that for the four-run content \(G\) one has
\[
 \operatorname{lcm}(D_1,D_2)\mid CG,\qquad G\mid C D_1D_2 .
\]
For \(m\ne\ell\), the second term divides \(|P_V^{|m-\ell|}-Q_V^{|m-\ell|}|\). Thus for independent multipliers any nonzero mismatch \(|m-\ell|=o(\max(k,\ell,m))\) gives \(\log G=o(\max(k,\ell,m))\); bounded nonzero mismatch leaves the mirror factor bounded. At exact equality \(m=\ell\), the original hybrid repeats twice and \(G=g_{k,\ell}(P_U^kP_V^\ell+Q_U^kQ_V^\ell)\). In particular \(\log G\ge(k+\ell)\log 3\). There is a genuine jump at zero mismatch.

## Why the mirror splits

Set \(u=A^k,v=B^\ell,w=B^m\). Translate and rescale the affine coordinate so the fixed points of \(U,V\) become 1 and 0 respectively. The product then has multiplier \(M=u^2vw\) and translation \((1-u)(1+uv)\). At every prime outside 2 and 3, changing back to the original coordinate alters \(\min(v_p(1-M),v_p(\text{translation}))\) by a bounded error, zero outside a fixed finite set: the original translation is \((1-M)f_V+(f_U-f_V)(1-u)(1+uv)\), so the argument works in both directions as for the two-run switch.

Locally the gcd of \(1-M\) with the product of the two factors lies between the lcm and product of the individual gcds, by taking valuations. For the first factor, \(M\equiv vw\bmod 1-u\). For the second, \(M=(uv)(uw)\equiv-uw\bmod 1+uv\). These give \(D_1,D_2\). Subtracting the two second-factor terms and using invertibility of \(A,B\) outside 2 and 3 shows \(D_2\mid\operatorname{num}_{2,3}(1-B^{|m-\ell|})\) for nonzero mismatch. The pointwise claim applies the two-run S-unit bound to \(D_1\). At exact equality, the two-fold geometric-series factor follows by composing the *entire hybrid* with itself, with no prime exclusions.

## The detuned factor also has a small mean

Fix a positive mismatch \(d\le N\), write \(m=\ell+d\), and let \(\ell,k\) range independently over \([1,N]\). For every fixed \(k\) the \(\ell\)-average of \(\log D_2\) is \(O_V(\tau(d))\). Indeed a prime-power layer has \(B\)-order \(t\mid d\). The requirement \(A^kB^\ell=-1\) modulo this prime power gives at most one residue class for \(\ell\bmod t\), so it occurs with probability at most \(2/t\) since \(t\le N\). The sum of \(\log p\) over all prime powers of exact order \(t\) is at most \(\log |P_V^t-Q_V^t|=O_V(t)\). Sum over \(t\mid d\); the same argument works over any shorter interval with the bound \(1/t+1/\text{interval length}\) in place of \(2/t\).

The \(k,\ell\)-average of \(\log D_1\) is \(O_{U,V}(1+\log N)\) uniformly over these shifts: the \(B\) exponent is \(2\ell+d\), and order \(t\le3N\) must divide it. That is at most two classes for \(\ell\bmod t\), hence probability \(O(1/t)\) in this range. The independent \(A\)-order gets the same inverse-order bound as before, and the dyadic order-cell estimate from the two-run law applies. Therefore averaging \(\log G\) over \(k,\ell,m\le N\) gives \(O_{U,V}(1+\log N)\), since \(\sum_{d\le N}\tau(d)=O(N\log(2N))\). For a given \(d\) in counting the cube, the truncated interval for \(\ell\) can be enlarged to \([1,N]\) for an upper bound on the total. The exactly resonant diagonal contributes only \(O(1)\) to the mean: it has \(N^2\) points of log content \(O(N)\).

The restriction of equal \(U\)-run lengths is essential to the displayed factorization. The result gives no descent guarantee and does not rule out other resonances in a full four-length family.
