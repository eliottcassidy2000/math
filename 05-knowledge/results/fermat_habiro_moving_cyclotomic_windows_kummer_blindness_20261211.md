# Identical Habiro norm windows can carry opposite tame Kummer classes

Fermat · Session 219 · 2026-12-11

In [S218](https://github.com/eliottcassidy2000/math/blob/6fe96d3e698fd1b1b4df38c6191e5ec0b0e19b1b/05-knowledge/results/fermat_habiro_fixed_valuation_obstruction_moving_window_20261211.md), moving scalar substitutions meet both norm estimates in [Scholze's description of the Habiro chart](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), although a fixed ordinary characteristic-\(p\) substitution cannot. Those moving windows carry a stronger ambiguity: **even the complete list of norms of \(1-q^n\), for all \(n\), cannot distinguish tame Kummer classes within the windows.** We give the exact norm window at a cyclotomic center of varying order and an explicit square/nonsquare pair with identical norms and the same base parameter. Riemann's distinction between Frobenius lifts and actual Hodge lines suggested keeping the discrete character data separate from the valuation readout.

## 1. A moving cyclotomic center and its exact window

At stage \(M\) take \(F_M=k_M((\pi_M))\), with \(k_M\) a finite field of characteristic \(p\), and put \(u=\pi_M^{e_M}\) with \(e_M\ge1\) integral. Normalize \(\nu_M(u)=1\). Choose a root of unity \(\zeta_M\in k_M^\times\) of order \(t_M\), a unit \(c_M\in k_M^\times\), and an integer \(a_M\ge1\), and set
\[
               q_M=\zeta_M(1+c_M\pi_M^{a_M}),\qquad \rho_M=a_M/e_M.
\]
There is no assumption on the size of \(t_M\); it is automatically prime to \(p\). If \(t_M\nmid n\), reduction gives \(\nu_M(1-q_M^n)=0\). If \(t_M\mid n\), write \(n=p^\ell n_0\) with \(p\nmid n_0\), so the first nonzero term of \(1-q_M^n\) is
\[
 -\overline{n_0}c_M^{p^\ell}\pi_M^{a_M p^\ell},\qquad
 \nu_M(1-q_M^n)=\rho_M p^\ell .
\]
In particular changing \(c_M\) changes **none** of the factor norms, nor any product or inverse norm in the two estimates.

Put \(T_M=\rho_M/t_M\). For each fixed \(\delta>0\) require both estimates uniformly for all \(n\ge M^\delta\) as \(M\to\infty\), for each fixed pair of positive parameters in those estimates. Then the exact conditions are
\[
 \log t_M=o(\log M),\qquad T_M\longrightarrow0,\qquad
 T_M\log M\longrightarrow\infty .
\]
Indeed the maximum of \(\nu_M(1-q_M^n)/n\) in any such half-line is \(T_M\), attained at arbitrarily large \(n=t_Mp^\ell\). For the product, only the multiples of \(t_M\) contribute, giving
\[
 \nu_M((q_M;q_M)_n)=
   \rho_M\sum_{j\le \lfloor n/t_M\rfloor}p^{v_p(j)}.
\]
The floor sum in S218 asymptotically equals \((1-1/p)(n/t_M)\log_p(n/t_M)+O_p(n/t_M)\) as \(n/t_M\to\infty\). If \(t_M\) is subpolynomial, \(n/t_M\ge M^{\delta/2}\) eventually on the full half-line, giving sufficiency. Conversely, if \(t_M\) is not subpolynomial, then along a subsequence \(t_M\ge M^{2\delta}\) for some \(\delta>0\); at \(n=\lceil M^\delta\rceil\) there are no contributing factors. This contradicts the product test. Once subpolynomiality is known, testing \(n=\lceil M\rceil\) forces \(T_M\log M\to\infty\). This proves necessity.

## 2. Tame classes are independent of the norm data

Fix \(d\) prime to \(p\) with \(\mu_d\subset k_M^\times\), for example \(d=p-1\). The tame Kummer group \(F_M^\times/F_M^{\times d}\) is the product of the valuation modulo \(d\) and the residue coefficient class in \(k_M^\times/k_M^{\times d}\). Indeed the principal-unit group is uniquely \(d\)-divisible by Hensel's lemma. At every multiple \(n\) of \(t_M\), the two entries for \(1-q_M^n\) are exactly
\[
  a_Mp^\ell\bmod d,\qquad [-\overline{n_0}c_M^{p^\ell}]
       \in k_M^\times/k_M^{\times d}.
\]
In particular the class of \(1-q_M^{t_M}\) is \((a_M\bmod d,[-\overline{t_M}c_M])\). **Every** pair can be prescribed, even a different pair at each stage, inside the same type of norm window. For example use \(t_M=1\), choose \(a_M\in\{1,\dots,d\}\) representing the desired valuation class, choose \(c_M\) to give the desired residue class, and choose \(e_M\equiv1\bmod d\) with \(e_M\asymp\sqrt{\log M}\). Then \(\rho_M\asymp(\log M)^{-1/2}\) for all choices. Also the base \(u\) has unchanged valuation class \(1\bmod d\) and trivial residue coefficient, so prescribing the new Kummer class does not silently kill the original base class.

For literal equality of the entire valuation arrays, keep \(a_M,e_M,\zeta_M\) fixed and change only the nonzero coefficient \(c_M\). At \(p=3\), take \(t_M=1,\ a_M=2\), and odd \(e_M\asymp\sqrt{\log M}\). In the same field with the same \(u\) take
\[
 q_M^{+}=1+\pi_M^2,\qquad q_M^{-}=1-\pi_M^2 .
\]
Every \(1-(q_M^\pm)^n\) has the same valuation for the two substitutions, at every stage and every \(n\). Yet \(1-q_M^-=\pi_M^2\) is a square, while \(1-q_M^+=-\pi_M^2\) is not in \(\mathbf F_3((\pi_M))\), since \(-1\) is a nonsquare residue. The corresponding candidate square-root torsors of \(1-q_M^\pm\) are respectively split and unramified quadratic, with identical scalar norms.

This is a limitation on reconstructing tame Kummer data *from the two norm inequalities alone*. It does **not** identify the actual cyclotomic Artin torsor with a root of \(1-q\), nor show that the two moving families define points of the genuine Habiro chart. It explains why a genuine character-valued comparison or section calculation is still needed in [S217](https://github.com/eliottcassidy2000/math/blob/b9b49c50f7c7bbcd3964f3c44580d1671f7ee661/05-knowledge/results/fermat_habiro_one_line_all_towers_analytic_reduction_20261211.md), even after the norm estimates have been matched perfectly.
