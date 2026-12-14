# Full cofactor overlap excludes every fresh cube based at q>m

In the [fixed \(+1\) full-prefix Type II setup](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md), take any \(m\ge4\). If a fresh power \(q^e\Vert D=mY-1\) has prime base \(q>m\) and \(e\ge3\), the terminal row is impossible. This removes the unspecified large-\(q\) cutoff in the general fresh-cube exclusion. The point is that the cofactor, not just the earlier power of \(q\), is necessarily in the prefix lcm.

Write \(D=sq^e\). Freshness forces \(s\) to be the least positive multiplier with \(sq^e\equiv-1\bmod m\); hence \(1\le s<m\) (and \(s,q\) are units modulo \(m\)). Put \(L=\operatorname{lcm}_{1\le v<Y}(mv-1)\). Then:
- \(s\mid L\): there is a \(v\) with \(1\le v\le s\) and \(mv\equiv1\bmod s\), with the \(s=1\) case automatic. This \(v\) is earlier since \(Y=(s q^e+1)/m>s\).
- \(q^{e-1}\mid L\): its least admissible multiplier is less than \(m<q\), so its first row modulus is less than \(sq^e\).
- \(q^e\nmid L\) by freshness; as \(q>s\) we have the **exact** overlap \(g=\gcd(D,L)=s q^{e-1}\).

If there is a compatible pair, write \(A=\max(a,c)\), \(B=\min(a,c)\), and \(u=Y/A\) so \(B\mid u\). Then
\[
 A\ge \tfrac12 s q^{e-1},\qquad
 u\le \frac{2q}{m}+\frac{2}{m s q^{e-1}}.
\]
Since \(m\ge4\) and \(q>m\) is prime, \(2q/m\) is not integral. Its distance below the next integer is at least \(1/m\), strictly exceeding the extra term here. Thus \(B\le u\le\lfloor 2q/m\rfloor\). On the other hand, \(A+B\equiv0\bmod q^{e-1}\) and \(mAu=sq^e+1\) force
\[
 0<m uB+1\equiv0\bmod q^{e-1}.
\]
For \(m=4\), the upper bound on \(u\) is \((q-1)/2\), giving \(m uB+1\le(q-1)^2+1<q^2\). For \(m\ge5\), \(m uB+1\le4q^2/m+1<q^2\) because \(q>m\). Both contradict \(q^{e-1}\ge q^2\). The argument does not restrict the exponent if \(q\le m\), and it does not decide the still-possible squares for general \(m\).

Compare the [multiplicative-character exclusion for even powers at \(m=4\)](https://github.com/eliottcassidy2000/math/blob/dec91911977d43dc506cf1b662a5345b02e6a0c0/research/erdos_straus_fresh_even_powers_quadratic_character_20261214.md) and the [independent all-row \(m=4\) classification](https://github.com/eliottcassidy2000/math/blob/0191ca1f7f286796a9986468f8137414cb89bddb/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md#addendum-complete-classification-for-m4-in-the-1-prefix-class). The general new point is that the cofactor cancels from the divisor budget for every \(m\), eliminating every large-base cube, not just all but finitely many. This is a first-hit construction result, not an unconditional representation theorem for \(4/p\).
