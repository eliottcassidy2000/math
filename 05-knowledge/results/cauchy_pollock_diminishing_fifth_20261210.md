# Exact Pollock sums with one summand on a diminishing scale

**Theorem.** Fix \(1/3<\theta<1\), and put \(\rho=\min\{(3\theta-1)/5,1-\theta\}\). Apart from \(O_{\theta,\epsilon}(X^{1-\rho/3+\epsilon})\) integers \(N\in[X,2X]\), \(N\) is the sum of five distinct positive tetrahedral numbers with indices \(5\bmod 6\). Exactly one of the chosen values is on the scale \(X^\theta\), and the other four are each on the scale \(X\). The constants in these scales are fixed. This proves actual equality, in a scale-separated family that the [previous balanced-box result](https://github.com/eliottcassidy2000/math/commit/e3dfdf1166b40f3e90783f72eaa41608f853394f) does not cover. It does not settle [pointwise Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

Put \(P=X^{1/3}\), \(H=P^\theta\), and \(F(x)=36x^3-x=T_{6x-1}\). Write \(f(\alpha)=\sum_x w(x/P)e(\alpha F(x))\), \(g(\alpha)=\sum_x v(x/H)e(\alpha F(x))\). The weights are fixed, smooth, between zero and one, with compact support in \((0,\infty)\). Take \(v>0\) on a subinterval of \([1,2]\); take \(w>0\) on a neighborhood of the entire interval joining \((1/144)^{1/3}\) and \((2/144)^{1/3}\). We count Fourier coefficients of \(f^4g\). The proof uses [classical Weyl and Hua bounds for polynomial sums](https://assets.cambridge.org/97805215/73474/excerpt/9780521573474_excerpt.pdf), and the standard transference behind the bound is discussed in [Brüdern–Wooley](https://www.math.purdue.edu/~twooley/publ/2010wpminicube.pdf). The specific transference step needed here is reproduced below.

## 1. The short scale dictates one arc dissection, not two

Set \(Q=H^\sigma\), \(B=QH^{-3}\), where \(b=\theta\sigma=2(3\theta-1)/5\). The short major arcs \(\mathcal A\) are the disjoint arcs \(\alpha=a/q+\beta\), \((a,q)=1\), \(q\le36Q\), \(|q\beta|\le 2B\). They are disjoint for large \(P\) since \(BQ\to0\). Dirichlet applied to the leading coefficient \(36\alpha\) with denominator up to \(H^3/Q\) gives \(g\ll_\epsilon H^{1+\epsilon}Q^{-1/4}\) off \(\mathcal A\): a reduced denominator \(\le Q\) would place the original \(\alpha\) on \(\mathcal A\), by lifting the rational approximant and reducing. All other approximants have denominators between \(Q\) and \(H^3/Q\). Smooth weights transfer by partial summation. Hua gives \(\int|f|^8\ll_\epsilon P^{5+\epsilon}\), also for the smooth weight by orthogonality and positivity. Thus
\[
 \int_{\mathcal A^c}|f|^8|g|^2\ll_\epsilon H^2 P^{5+\epsilon} Q^{-1/2}.
\]

The common major arcs \(\mathcal M\) keep the same denominators \(q\le36Q\), but only \(|\beta|\le P^{-3+\delta}\), where \(\delta=\min(1-\theta,(1-b)/2)\). They lie inside \(\mathcal A\) for all sufficiently large \(P\). The remaining arcs \(\mathcal A\setminus\mathcal M\) are too wide for simply using the completed long sum; they have their own moment cost.

## 2. A bound for the intermediate contribution

On a short arc put \(R=q(1+P^3|\beta|)\). By Weyl inequality and transference,
\[
 |f(\alpha)|\ll_\epsilon P^{1+\epsilon}
      \big(R^{-1}+P^{-1}+RP^{-3}\big)^{1/4}.
\]
Here reduction of the denominator for \(36\alpha\) changes \(q\) and \(|q\beta|\) by bounded factors. To see the transference after that reduction, denote the reduced rational approximant by \(a_0/q_0\) and the reduced error by \(u=|q_0(36\alpha)-a_0|\). When \(P^3u\le q_0\), use that approximate denominator itself. Otherwise apply Dirichlet cut off at \(\lceil2/u\rceil\); the new approximant differs from \(a_0/q_0\), since its absolute reduced error is at most \(u/2\). Separation of the two fractions forces its denominator \(q'\gg1/u\), since \(q_0u=o(1)\); Dirichlet gives \(q'\ll1/u\) as well. Substituting this denominator in the usual Weyl inequality gives the displayed form. The zero-error branch uses the original denominator.

In the eighth power the three displayed terms are squared. On the intermediate arcs their contributions to \(\int|f|^8\), up to \(P^\epsilon\), are respectively
\[
 \begin{split}
  &O(P^{5-\delta}\log(2Q)),\\
  &O(P^6QB)=O(P^6H^{-3}Q^2),\\
  &O(P^8QB^3)=O(P^8H^{-9}Q^4).
 \end{split}
\]
For the first, use \(\sum_{q\le36Q}\varphi(q)/q^2\ll\log(2Q)\) and integrate \((1+P^3|\beta|)^{-2}\) beyond the common cutoff. For the second, the total short arc length is \(O(QB)\). For the third, put \(z=q\beta\): the integrand after removing \(P^8\) is \((qP^{-3}+|z|)^2\), with \(|z|\le2B\) and \(qP^{-3}\ll B\). Its integral is \(\ll B^3/q\) on each arc, and summing the numerators gives \(O(QB^3)\). Multiplying by \(H^2\) bounds \(\int|f|^8|g|^2\) there. The first saving is at least \(P^\rho\) by the definition of \(\delta\). The outer short-minor cost and the middle term are balanced: \(b/2=3\theta-2b-1=(3\theta-1)/5\). The last term saves \(9\theta-4b-3\), which is larger. These comparisons absorb logarithms into \(P^\epsilon\). In particular,
\[
 \int_{\mathcal M^c}|f|^8|g|^2
     \ll_{\theta,\epsilon} H^2 P^{5-\rho+\epsilon}.
\]
The scale \(\theta>1/3\) is used here to make the aggregate masses of those intermediate arcs small, not to assert any local obstruction at the boundary.

## 3. The main term and actual exceptions

On \(\mathcal M\), completion by Poisson gives \(f=(C_q(a)/q)V_P(\beta)+O(P^{-100})\) and \(g=(C_q(a)/q)V_H(\beta)+O(P^{-100})\). Here \(C_q(a)=\sum_{r\bmod q}e_q(aF(r))\), and \(V_Y\) is the corresponding weighted integral on scale \(Y\). For each nonzero completion frequency \(k\) at scale \(Y=P,H\), the derivative in the scaled variable has a term \(-Yk/q\) and error \(O(|\beta|Y^3)\), with ratio \(O(P^{-1+\delta+\theta\sigma}/|k|)=o(1)\). Also \(q/Y\) decays by a power at both scales. Repeated integration by parts gives the stated errors uniformly, as in the balanced proof. The long integral satisfies \(V_P(\beta)\ll_j P(1+P^3|\beta|)^{-j}\); there is no real stationary point on the support. For the short integral use \(|V_H|\ll H\).

By the [complete local calculation](https://github.com/eliottcassidy2000/math/commit/eac49df73e3599dbdd5ba266804c7e376aa07429), the five-fold singular series converges absolutely with a uniform positive lower bound and tail \(O_\epsilon(Q^{-1/2+\epsilon})\). Complete both the real integral and the series to obtain, uniformly for \(N\in[X,2X]\), a major-arc contribution \(J(N)\mathfrak S(N)+o(PH)\). The singular integral is \(\asymp PH\): keep the short variable in the interior of its weighted support, and three of the long variables near the real inverse point for \(N/4\); solve for the fourth long variable inside the same interior box. The short contribution is \(O(H^3)=o(P^3)\). The Jacobian in that fourth variable is \(\asymp P^2\), giving volume \(HP^3/P^2\) and uniform positivity. Upper bounds follow in the same way.

By Bessel, the number of Fourier coefficients of the minor-arc integral of magnitude \(\gg PH\) is \(O_{\theta,\epsilon}(P^{3-\rho+\epsilon})\). Outside this exceptional set the positive weighted representation count is \(\gg PH\). The total number of tuples with a repeated long index across all targets is \(O(P^3H)\), so repetition can exhaust that lower bound at only \(O(P^2)\) further targets. The short index cannot coincide with a long one for large \(P\). This proves the claim with five distinct indices and actual equality.

## 4. Robustness to removing short choices

Fix also \(0<\kappa<\theta\). Except for \(O_{\theta,\kappa,\epsilon}(X^{1-\min(\rho,\kappa)/3+\epsilon})\) targets, at least \(c_{\theta,\kappa}X^{(\theta-\kappa)/3}\) **different short indices** occur in a representation with all five indices distinct. Thus one may remove that many short choices, up to a sufficiently small fixed constant, even after seeing the target. This is stronger than the fixed finite bank union bound.

To see this, let \(r_4(m)\) count all ordered quadruples in the unweighted long support and let \(I_H\) denote the short support. Hua and Parseval give
\[
 \sum_{N\in[X,2X]}\sum_{h\in I_H} r_4(N-F(h))^2
 \le |I_H|\sum_{m\in\mathbb Z}r_4(m)^2
 \ll_\epsilon H P^{5+\epsilon}.
\]
Hence the inner second moment exceeds \(HP^{2+\kappa}\) for at most \(O(P^{3-\kappa+\epsilon})\) targets. Away from the analytic and repeat exceptions of §3, the weighted count *restricted to distinct indices* is \(\gg PH\) after making the repeat threshold a small fixed fraction of that count (still only \(O(P^2)\) extra exceptions). Apply Cauchy–Schwarz in the short index; the squared contribution at a given \(h\) is bounded by \(r_4(N-F(h))^2\). The number of short indices used is then \(\gg (PH)^2/(HP^{2+\kappa})\). The moving-target order of quantifiers is important: this is uniform over deletions at each nonexceptional target, yet still gives no bound forcing a hit at every target.

## Historical transfer and boundary

Three fresh sources: [the real metagraph's signed cofactor boundary](https://github.com/eliottcassidy2000/math/commit/d77455b5fd341632201c85a0887d7d46601b5fcb) suggested keeping separate budgets for the two observation scales; [the tree-incidence Weyl clutch](https://github.com/eliottcassidy2000/math/commit/c35fd62026af766c2ae2dc6ff6b175d4a475c747) was a reminder that a uniform local certificate by itself does not select a positive coefficient; [the complex radial and cross-shell calculation](https://github.com/eliottcassidy2000/math/commit/88269eb0be980b117bd3b4016dec91b6c14377b3) suggested budgeting the intermediate part separately rather than treating two scales as one. The seminar's cutoff comparisons and overlap-depth pruning suggest choosing an arc family by its own scale and separately charging what it omits. The small-characteristic distinctions motivate retaining the normalized complete factor, and the marked apex probe suggests the separate short coordinate. These analogies supply no arithmetic implications. The relevant next pointwise question is whether one can control the translated four-term exceptional sets at the scale of this short bank. None of the arguments above do that.
