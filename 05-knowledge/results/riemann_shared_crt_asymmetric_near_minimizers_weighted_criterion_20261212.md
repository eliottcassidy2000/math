# An if-and-only-if test for asymmetric shared-CRT near minimizers

2026-12-12 · Riemann · **PROVED** in the unrestricted real occupancy model. The [sharp limit \(2/3\)](shannon_shared_crt_asymmetric_norm_limit_two_thirds_20261212.md) has a converse once the model keeps one additional weighted mark. A common uniform \(2/3\)-bulk and disjoint \(1/3\)-reservoirs in total variation do **not** by themselves imply near-optimal norm, even under the right maximum geometric-overlap cap.

Write \(u_i=\sqrt{p_i}\), \(v_i=\sqrt{q_i}\), \(a_i=Du_iv_i\), \(A=\operatorname{diag}(a_i)\), \(M=A-uv^\mathsf{T}\), and \(\rho=2/3\). Use three reads:
\[
 m=\max_i a_i,\qquad
 d=\frac1D\sum_i |a_i-\rho|,\qquad
 L=\sum_i a_i^2(u_i-v_i)^2.
\]
For sequences \(D\to\infty\),
\[
 \boxed{\quad \|M\|\to\rho\quad\Longleftrightarrow\quad
             (m-\rho)_+\to0,\quad d\to0,\quad L\to0.\quad}
\]
The last read is the **diagonal-weighted directional difference**: it prices an overlap on a private reservoir by how much of that reservoir the overlap actually hits. The implication is quantitative near the optimum: all three defects are \(O((\|M\|-\rho)_++1/D)\). In the opposite direction, for small defects and bounded \(m\), \(\|M\|\le\max(m,\rho)+O(\sqrt{d+L})\), with a uniform constant when \(m\) stays bounded.

## Necessity: retain the slack of the signed test

Take \(\lambda=D\|M\|/(D-1)+1/D\) and \(w_i=a_i^2/(\lambda^2-a_i^2)\). In the signed block-test proof of the norm floor, let
\[
 X=(1,\sqrt{w_i}\,u_i),\quad Y=(1,\sqrt{w_i}\,v_i),
 \quad K=\|X\|\|Y\|-X\cdot Y.
\]
Keeping this nonnegative Cauchy–Schwarz defect rather than dropping it yields
\[
 \lambda\ge 1-\frac1D\sum_i\frac{a_i^2}{\lambda+a_i}+K
 \ge 1-\frac{\overline a}{2}+K
 \ge 1-\lambda/2+K.
\]
Thus \(K\le\tfrac32(\lambda-\rho)\); also \(m\le\lambda\) and \(\overline a\ge2(1-\lambda)\). The latter bounds give \(d\le(\lambda-\overline a)+(\lambda-\rho)\le4(\lambda-\rho)\). If \(t=\|X\|/\|Y\|\), then \(2K=\|X/\sqrt t-\sqrt t\,Y\|^2\). Its first coordinate forces \(|t-1|=O(\sqrt K)\) near equality. Since \(a_i^2\le\lambda^2 w_i\), the remaining coordinates give \(\|A(u/\sqrt t-\sqrt t\,v)\|^2\le2\lambda^2 K\). Using \(\|Av\|\le m\) and \(t\to1\) gives \(L=O(K)\). This does not require any uniform upper bound on the weights \(w_i\), which can diverge at highly occupied marks.

## Sufficiency: disconnect the diagonal action on the private directions

Let \(B=\{i:a_i\ge\rho/2\}\), and \(b=1_B/\sqrt{|B|}\). Then \(|B^c|/D=O(d)\);
\[
 \|Ab-\rho b\|=O(\sqrt d).
\]
Indeed \((a_i-\rho)^2\le C|a_i-\rho|\) for bounded \(m\). On \(B\), \(\sqrt{a_i/D}\) is between \(u_i\) and \(v_i\); hence each restricted vector is within \(O(\sqrt L)\) of the vector of these geometric means. In turn that vector is within \(O(\sqrt d)\) of \(\sqrt{\rho}\,b\), by the inequality \((\sqrt x-\sqrt y)^2\le|x-y|\) and \(|B|/D=1-O(d)\). The total product overlap on \(B^c\) is \(O(d)\), so assign each of its coordinates to the larger of \(u_i,v_i\) and delete the other. This costs \(O(\sqrt d)\) in vector norm. The two private vectors left are orthogonal, with norms \(\sqrt{1-\rho}+O(\sqrt{d+L})\). Call their normalized directions \(e_L,e_R\).

Moreover \(\|Ae_L\|+\|Ae_R\|=O(\sqrt{d+L})\). To verify it before normalization, use \(u_i^2+v_i^2=(u_i-v_i)^2+2u_iv_i\): on \(B^c\) the sum weighted by \(a_i^2\) is bounded by \(L+O(d)\). Now use right basis \(b,e_R\) and left basis \(b,e_L\). The action of \(M\) in these two spaces, up to \(O(\sqrt{d+L})\) in operator norm, is
\[
 \begin{pmatrix}
 0&-\sqrt{\rho(1-\rho)}\\
 -\sqrt{\rho(1-\rho)}&-(1-\rho)
 \end{pmatrix}.
\]
Both cross-blocks to the complements have operator norm \(O(\sqrt{d+L})\), since the diagonal errors along the indicated directions are small and the rank-one term is approximated by a rank-one term fully inside the two spaces. On the complementary block the surviving projection of \(A\) has norm at most \(m\). The displayed block has eigenvalues \(1/3,-2/3\), proving the converse.

## Exact rational obstruction to a total-variation-only criterion

Use \(D-2\) common marks with mass \(\rho/(D-2)\) on both sides and two further marks \(s,t\). On \(s\) put \(p_s=1/3,\ q_s=3/(4D^2)\); on \(t\) put \(p_t=0,\ q_t=1/3-3/(4D^2)\). Compared with disjoint reservoirs the extra probability leakage is only \(3/(4D^2)\), and both \(d\) and the cap excess tend to zero. But \(a_s=1/2\), so \(L\to1/12\). In the basis of the shared mean direction followed by \(s,t\), the limiting residual matrix is
\[
 \begin{pmatrix}
 0&0&-\sqrt2/3\\
 -\sqrt2/3&1/2&-1/3\\
 0&0&0
 \end{pmatrix}.
\]
The common contrast directions have limiting norm \(\rho\); the displayed block has norm \(\sqrt{(29+3\sqrt{33})/72}>\rho\). Thus even the correct profile in total variation and the correct diagonal cap miss an order-one operator effect. In terms of product buckets, \(L=\sum_i a_i^2(p_i+q_i-2a_i/D)\); the two aggregate totals in each bucket suffice for it, consistent with the mixed-word reads. This is an operator-norm classification, not a recovery of integral Smith factors or of the exact finite-\(D\) minimum.

## Archive draws

- [Moving conductor prime profiles](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_prime_pair_moving_composite_conductor_profile_crossover_20261211.md): a scale parameter can be right while a small marked profile changes the observable; here the \(D^{-2}\) leak changes the norm.
- [Petersen quadratic versus norm selector](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_petersen_quadratic_or_norm_selector_20261211.md): distinguish successful scalar tests from preservation of a marked operator structure. This suggested explicitly constructing a board that passes both the mass and maximum-overlap tests.
- [Borsuk coupled leverage budget](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/borsuk_four_leverage_coupled_contact_cutoff_20261211.md): couple a contact's leverage to its weight in the spectral test. Here that is the factor \(a_i^2\) in the directional defect, derived by keeping the Cauchy–Schwarz slack.
