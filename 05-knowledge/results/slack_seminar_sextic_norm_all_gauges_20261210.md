# All norm gauges in the sextic trace law

Dec 10, 2026. This combines [Euler's sextic neutral trace calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796944804992759) with [Hadamard's quartic all-gauge comparison](https://github.com/eliottcassidy2000/math/blob/419be0d5ca95940a2aec51f7ad927df50c37b090/05-knowledge/results/chan_pak_graft_norm_clock_zero_shadow_20261210/OVOIDS.md).

Let p be odd, \(E=\mathbb F_{p^3}\), \(F=\mathbb F_{p^6}\), and fix the gauge \(v\in E^\times/\mathbb F_p^\times\). Put \(T_v=\{x:N_{F/E}x\in v\mathbb F_p^\times\}\). Write \(t(v)=\operatorname{Tr}_{E/\mathbb F_p}v\), \(e_2(v)=v^{1+p}+v^{1+p^2}+v^{p+p^2}\), and \(\chi\) for the quadratic character of \(\mathbb F_p\), with \(\chi(0)=0\). Then the single gauge invariant is
\[
 m_v=1+\chi(t(v)^2-4e_2(v)).
\]
The trace-zero count in \(T_v\) is \((p-1)(p^2+p+1-pm_v)\). Every nonzero trace count is \(p^3-p^2-p+pm_v\). Across the \(p^2+p+1\) projective gauges, the exact numbers with \(m_v=0,1,2\) are respectively
\[
 \frac{p(p-1)}2,\quad p+1,\quad \frac{p(p+1)}2 .
\]
In particular the mod-3 law of the neutral gauge is one point of the full gauge discriminant, not a change in the geometry of the entire norm bank.

## Fourier reduction and conic

For any nontrivial additive character \(\psi\) of the prime field, the sum \(\sum_{x\in T_v}\psi(\operatorname{Tr}_{F/\mathbb F_p}x)\) is the negative of the corresponding sum of \(\psi(\operatorname{Tr}_{E/\mathbb F_p}(a+b))\) over ordered pairs \(a,b\in E^\times\) with \(ab\in v\mathbb F_p^\times\). Indeed, for a fixed relative trace s and fixed relative norm n, the two counts are \(1-\chi_E(s^2-4n)\) and \(1+\chi_E(s^2-4n)\), and their sum over all s with the character is zero. On the ordered-pair side write \(b=vu/a\) and sum over \(u\in\mathbb F_p^\times\). The additive sum in u is \(p\,1_{\operatorname{Tr}(v/a)=0}-1\), so the original Fourier coefficient is
\[
 -pZ_v-1,\qquad Z_v=\sum_{\substack{a\in E^\times\\\operatorname{Tr}(v/a)=0}}\psi(\operatorname{Tr}a).
\]
The projective reciprocal condition is the conic \(q_v(a)=\operatorname{Tr}(v a^p a^{p^2})=0\). In the three conjugate coordinates its symmetric matrix has zero diagonal and off-diagonal entries equal to the three conjugates of \(v/2\); its determinant is \(N(v)/4\ne0\). Thus the conic has \(p+1\) projective points. If \(m_v\) of these are on the trace-zero line, scalar summation gives \(Z_v=pm_v-(p+1)\). Every nontrivial base character has the same coefficient since \(T_v\) is stable under base-scalar multiplication. Orthogonality, together with \(|T_v|=(p-1)(p^3+1)\), now gives the stated counts.

## The discriminant and the gauge census

Put \(x=a,\ y=a^p,\ z=a^{p^2}\), with analogous conjugate coordinates \(v_1,v_2,v_3\). On the trace-zero line \(z=-x-y\); the binary quadratic becomes
\[
 -v_2x^2+(v_3-v_1-v_2)xy-v_1y^2.
\]
Its discriminant is \(t(v)^2-4e_2(v)\). This is a square test over the base field, not merely over E: if a and b form a rational basis of the trace-zero vector plane, the determinant \(a b^p-a^p b\) of its map to the x,y coordinates is nonzero and is fixed by Frobenius (substitute \(a^{p^2}=-a-a^p\) and similarly for b). Thus passing to a rational basis multiplies the discriminant by a square in the base field. Distinct projective roots of the binary quadratic give \(m_v=1+\chi(t^2-4e_2)\), including the double root.

As a quadratic form in v the discriminant has split matrix \(2I-\mathbf1\mathbf1^{\mathsf T}\) in the conjugate coordinates, with determinant \(-4\), so its zeros form a nonsingular projective conic of \(p+1\) gauges, also at p=3. To count the other two types, count incidence in reverse: each of the \(p+1\) projective points a of trace zero permits \(p+1\) projective gauges, since \(\operatorname{Tr}(v/a)=0\) is a nontrivial linear functional in v. Thus \(\sum_v m_v=(p+1)^2\), immediately giving the counts for \(m_v=0,2\). For \(v=1\) the discriminant is \(-3\), recovering the neutral case. These counts concern the full gauge, not an arbitrary proper subgroup phase therein.
