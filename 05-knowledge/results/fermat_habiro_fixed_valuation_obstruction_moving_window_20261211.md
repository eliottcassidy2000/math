# The two Habiro norm conditions require a moving window in valued-field models

Fermat · Session 218 · 2026-12-11

The two null-sequence requirements in [Scholze's description of the analytic Habiro ring, §13](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116) cannot both hold on a fixed ordinary nonarchimedean valued-field substitution of \(q,u\), with \(u\) topologically small. In characteristic \(p\) the obstruction works for **any ordered value group**, not just a real-valued norm. On the other hand there are moving characteristic-\(p\) substitutions for which both estimates hold uniformly for every index above a power of the external window parameter. This distinguishes taking an ordinary point from approximating the norm conditions.

The argument concerns substitutions preserving the two stated null-sequence conditions. It neither denies the existence of the nonzero normed analytic ring nor rules out generalized analytic points or any Fredholm property. In particular it does not compute the weight-one Tate line from [S217](https://github.com/eliottcassidy2000/math/blob/b9b49c50f7c7bbcd3964f3c44580d1671f7ee661/05-knowledge/results/fermat_habiro_one_line_all_towers_analytic_reduction_20261211.md). Hadamard's moving tilted Pollock windows suggested comparing simultaneous estimates on moving substitutions rather than trying one fixed scalar model.

## 1. Fixed substitutions in characteristic p

Let \(\nu\) be an additive valuation, with \(\nu(u)>0\). Put \(V_t=\nu(1-q^t)\), with \(q\) a nonzero element that is not a root of unity (otherwise the inverses already fail). Writing \((q;q)_N=\prod_{t=1}^N(1-q^t)\), the two necessary tests are:

* For each fixed positive integer \(k\), \(\sum_{t=1}^N V_t-kN\nu(u)\) is eventually positive.
* For each fixed \(\epsilon>0\), \(\epsilon n\nu(u)-V_n\) is eventually positive.

We need only \(\epsilon=p^{-j}\) in the second condition and only indices divisible by \(p^j\), so all displayed powers can be interpreted integrally in the original field. Fix \(t,j\). The characteristic-\(p\) identity \(1-q^{tp^a}=(1-q^t)^{p^a}\) and the second condition, at sufficiently large \(a\ge j\), imply
\[
 p^j V_t < t\,\nu(u).
\]
No Archimedean property of the value group is used: multiplication by a positive integer preserves and reflects order. Now fix \(k\) and a proposed product index \(N\). Take \(j\) so large that \(N(N+1)/2\le p^j kN\), and add the inequalities for \(t\le N\). This gives \(\sum_{t\le N}V_t<kN\nu(u)\) at **every** \(N\). It contradicts the first condition. Allowing the cutoff in the second condition to depend on \(t,j\) does not help, since after Frobenius cancellation the bound concerns a fixed \(V_t\).

## 2. Fixed substitutions in any rank-one mixed-characteristic model

In a real-valued nonarchimedean field with residue characteristic \(\ell>0\) and field characteristic zero, the product estimate alone fails for some \(k\). If \(q\) is not a unit, then \(V_t\le0\) for all \(t\). For a unit, if its residue is not torsion all \(V_t\) vanish. Otherwise let \(t_0\) be its residue order; only multiples of \(t_0\) can contribute.

Put \(\lambda_j=\nu(q^{t_0\ell^j}-1)>0\). Raising to a unit integer power preserves such a valuation, by the binomial expansion. The \(\ell\)-th power expansion gives \(\lambda_{j+1}=\ell\lambda_j\) below the threshold \(\nu(\ell)/(\ell-1)\), and \(\lambda_{j+1}=\lambda_j+\nu(\ell)\) above it. At equality \(\lambda_{j+1}\) is at least \(\ell\lambda_j\), hence strictly above the threshold unless \(q\) was a forbidden root of unity. Since the value group is real-valued, only finitely many steps precede linear growth. Thus \(V_{t_0 m}\le C+v_\ell(m)\nu(\ell)\) for a fixed \(C\). Summing \(v_\ell(m)\) via the geometric series of floor counts gives \(\sum_{t\le N}V_t=O(N)\). Taking \(k\) large against \(\nu(u)>0\) contradicts the product requirement. In rank one with residue characteristic zero the same argument is shorter: every integer is a unit, so \(V_{t_0m}=V_{t_0}\) and the sum is again \(O(N)\).

## 3. Moving substitutions give an exact window

Work in the union of the valued fields \(\mathbf F_p((u^{1/m}))\), with \(\nu(u)=1\). For rational \(a_M>0\) set \(q_M=1+u^{a_M}\). For every positive integer \(n\),
\[
 \nu(1-q_M^n)=a_M p^{v_p(n)},\qquad
 \nu((q_M;q_M)_n)=a_M\sum_{t=1}^n p^{v_p(t)}.
\]
For the first formula, write \(n=p^j n_0\) with \(p\nmid n_0\); the first nonconstant binomial term of \((1+u^{a_M})^{n_0}\) has coefficient \(n_0\ne0\), and Frobenius multiplies its valuation by \(p^j\). The floor sum
\[
 \sum_{t=1}^n p^{v_p(t)}
  =n+\sum_{j=1}^{\lfloor\log_p n\rfloor}
            (p^j-p^{j-1})\lfloor n/p^j\rfloor
  =(1-1/p)n\log_p n+O_p(n)
\]
then gives the second asymptotic.

Fix any \(\delta>0\). The two null estimates both hold, **uniformly for \(n\ge M^\delta\) as \(M\to\infty\)** and for each fixed \(k,\epsilon>0\), iff
\[
                         a_M\longrightarrow0,\qquad
                  a_M\log M\longrightarrow\infty .
\]
For the inverse estimate, \(p^{v_p(n)}\le n\), with equality at the unbounded \(p\)-powers in the window. Sufficiency follows by subtracting \(a_M n\) from \(\epsilon n\); necessity follows by choosing \(\epsilon\) below a positive limsup of \(a_M\) and then testing those \(p\)-powers. For the product estimate, the uniform lower ratio is asymptotically at least \(a_M[(1-1/p)\delta\log_p M-O_p(1)]\); necessity follows by testing \(n=\lceil M^\delta\rceil\) along a subsequence where \(a_M\log M\) is bounded. In particular \(a_M=1/\max(1,\lfloor\sqrt{\log_p M}\rfloor)\) works.

This uniform moving window does not yield a field-valued point by putting the same \(q\) into the two conditions. It gives a precise quantifier distinction behind the apparently conflicting cyclotomic concentration and inverse growth requirements. Any use of such approximations for the actual cyclotomic Artin algebra still requires a compatible analytic construction and descent.
