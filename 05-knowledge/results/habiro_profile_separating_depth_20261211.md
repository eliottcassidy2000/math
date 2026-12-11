# The exact difference degree for detecting an entire Kummer layer

**Proved.** In the split-prime arithmetic profile model of [the divided-power filtration](habiro_kummer_profile_difference_filtration_and_first_layers_20261211.md), let a nontrivial target quotient be
\[
             Q=\prod_i C_{p^{a_i}},\qquad a=\max_i a_i,\quad
             s=\#\{i:a_i=a\},\quad D=p^{a-1},
\]
with \(p\) odd. Say \(m\) profiles detect this layer if their common translation stabilizer in \(Q\) is trivial. The smallest achievable maximum difference degree is exactly
\[
                     \begin{cases}
                        D & m\ge s,\\
                        D+1 & 1\le m<s .
                     \end{cases}
\]
The profiles witnessing sharpness can have reciprocity sum zero at each chosen split prime, so no auxiliary prime is needed for these constructions. The statement is about arithmetic profiles, not analytic Habiro realization.

## 1. The endpoint \(D\) only sees a linear map on the largest socle

Write \(P_d\) for profiles of difference degree at most \(d\). A basis is indexed by \(\prod_i\binom{x_i}{\beta_i}\), with \(0\le\beta_i<p^{a_i}\) and \(\sum_i\beta_i\le d\). Translation by \(p^{a_i-1}\) in a largest factor lowers \(\beta_i\) by \(D\) in characteristic \(p\). It thus fixes every profile of degree less than \(D\). At degree \(D\) the only term that can change is \(\binom{x_i}{D}\) by itself; every other index must be zero. The change is a constant, equal to the coefficient of that term. Accordingly the \(s\) order-\(p\) directions coming from the largest factors are detected by an ordinary \(m\times s\) linear matrix of coefficients. If \(m<s\) its kernel contains a nonzero translation fixing every profile. This is stricter than asking whether any single coordinate is individually visible in some difference.

For the upper bounds, let \(y_i=\binom{x_i}{p^{a_i-1}}\), the high digit, and \(\ell_i=x_i\bmod p\), the low digit. If \(a_i>1\), set \(f_i=y_i\ell_i\); this has degree \(p^{a_i-1}+1\) by Lucas, since the high and low digits are disjoint. If \(a_i=1\), set \(f_i=\ell_i^2\), of difference degree two. For a socle translation with components \(p^{a_i-1}t_i\), the change in \(f_i\) is \(t_i\ell_i\) in the first case and \(2t_i\ell_i+t_i^2\) in the second. The linear parts on different low digits cannot cancel. Thus the single profile \(\sum_i f_i\), of degree at most \(D+1\), has no nonzero order-\(p\) stabilizer. Any nonzero subgroup of a finite abelian \(p\)-group contains a nonzero element of order \(p\), so this proves full detection.

For \(m\ge s\), take the \(s\) separate high digits in the largest factors and add the sum of the shorter-factor \(f_i\)'s to the first profile. The shorter terms have degree at most \(D\) (there are none if \(a=1\)). A nonzero short-factor translation gives a nonconstant change on the first profile, whereas the largest-factor translations only give constants. After the short directions vanish, the \(s\) independent high digits exclude every remaining socle translation. Extra profiles may be zero. The [finite replay](../../04-computation/experiments/habiro_profile_separating_depth_20261211.js) verifies separation on complete socles in several mixed groups.

## 2. Minimal fields and the single-prime implementation

For any desired fixed field \(E^H\) in the abelian tower, apply the theorem to \(Q=\operatorname{Gal}(E/\mathbf Q)/H\) and pull back the profiles. Pullback preserves difference degree exactly by surjectivity of the quotient on both points and directions. The common stabilizer upstairs is then exactly \(H\), so the least realizing field is \(E^H\). For the trivial quotient the detecting degree is zero.

Let \(T=\sum_i(p^{a_i}-1)\), the top divided-power degree on \(Q\). Every profile of degree less than \(T\) has zero sum: in each cyclic factor \(\sum_{x=0}^{p^b-1}\binom{x}{j}=\binom{p^b}{j+1}\), which vanishes mod \(p\) except for the top \(j=p^b-1\). The sharp constructions above always have degree below \(T\). For a cyclic \(Q\) the construction uses \(D<T\); for at least two factors over odd \(p\), \(D+1<T\). Thus each prescribed profile can be supported on its own split rational prime without a compensating place, by reciprocity and the inherited fixed-character cup realization. This is an existence result for shortest separating profiles, not a claim that an arbitrary profile of any degree can dispense with the auxiliary.

## 3. Forgetting constants costs one degree regardless of the number of marks

If translations are allowed to change each profile by its own constant, then at degree at most \(D\) the entire order-\(p\) socle of the largest factors is invisible, no matter how many profiles are used: the difference is always constant. At degree \(D+1\) the single profile \(\sum_i f_i\) remains separating modulo constants, since its difference under any nonzero socle translation has a nonzero linear part on some low digit. A subgroup that stabilizes the class modulo constants still contains an order-\(p\) element if nontrivial. Thus the shortest separating degree after quotient by rational constant profiles is **always \(D+1\)**. The strict distinction occurs when enough actual marked readings already separate at \(D\).
