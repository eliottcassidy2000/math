# A Markov physical seam cannot be repaired by any landing-history gauge

2026-12-12. [Euler's endpoint-only obstruction with a bottom type](https://app.slack.com/archives/C0CR5PHT4LR/p1797042012139479)
extends to **every finite physical poset**, with no bottom
assumption. It also applies to a bounded function of any finite
landing history, or a bounded continuous function of the entire
one-sided landing past. If the layer transition matrix is strictly
positive, a greedy physical copy has an exact size-only martingale
seam after such a correction **only in the iid case**, with the
original Möbius balance. No nonconstant landing history can replace
the request-dependent corrector of the
[Markov functional CLT](kaczynski_same_word_markov_copy_delayed_functional_clt_20261212.md).

## 1. First-step identity on the full history

Let \(a\) be the next demand, \(U(a)\) its principal upper set,
\(s(a)>0\) its physical size, and \(H\) the target history ending
in \(b\). The next landing is the first positive hit of \(U(a)\).
For any bounded landing-history potential \(\phi\), write
\(M_a(H)\) for the conditional mean of the new target mass plus
the change of \(\phi\) at this hit. If \(H'\) is the one-step
updated history, put
\[
              R(H)=\mathbb E[s(X_1)+\phi(H')-\phi(H)\mid H].
\]
Splitting at the first step gives exactly
\[
       M_a(H)=R(H)+
             \mathbb E[\mathbf1_{\{X_1\notin U(a)\}} M_a(H')\mid H].
\]
Thus if \(M_a(H)=\Gamma s(a)\) identically, then
\[
               P_b(U(a))=\frac{R(H)}{\Gamma s(a)}
                         \quad\text{for every }a,H.
\]

For finite history length this identity is necessary not just
for a formal comparison from all histories but for a martingale
after any fixed first omission in the actual same word. Indeed
every finite landing history ending in \(b\), followed by any
demand \(a\), has positive frequency in the independent pair
model: force a finite stretch of direct hits by setting each
demand equal to its target letter, and then choose \(a\) on
the source chain. Positivity gives this stretch positive
probability and the same-word finite-context block transfer
gives its positive frequency along the actual greedy search.
All these histories are consequently tested by the martingale
condition. For continuous full-past potentials, finite histories
are cylinder neighborhoods. The conditional mean of the
potential change is continuous by the uniform hitting tail
(the finitely many short paths give continuous functions and
the tail is uniformly small). So the same condition extends from
actual histories dense in every cylinder to the whole past space.
The filtration is the full explored word through each landing.

## 2. The zeta matrix makes the row test rigid

Let \(Z_{a,c}=\mathbf1_{c\in U(a)}\) be the poset zeta matrix,
invertible in a linear extension. Put \(g=Z^{-1}(1/s)\), with
\(1/s\) taken coordinatewise. The identity above says every
row of \(P\), viewed as a column, is \((R(H)/\Gamma)g\).
Since each row sums to one, \(\sum g\ne0\) and the multiplier
is the same in every row. This proves **iid necessity**, even
for a singular strictly positive \(P\). Its sole allowed law
is \(\pi=g/\sum g\), and it must be positive. In that case
\(\Gamma=(\sum g)\sum_a \pi_a s(a)\), and the zero potential
already realizes the seam by the iid first-hit formula.
For a preorder with physically equivalent layers, apply the
argument after collapsing equivalence classes: only the
observable row on those classes is forced to be iid.

The exact bottom hypothesis in the earlier endpoint argument
was a way to identify one Poisson equation. The zeta basis
eliminates that hypothesis and the choice of potential at once:
each set is a separate first-step test, and normalizing the
rows removes the common signed factor.

## 3. A robust version

Let \(\varepsilon\) bound the absolute drift error
\(\sup_{a,H}|M_a(H)-\Gamma s(a)|\), and put
\(K=2\|Z^{-1}\|_{\infty\to1}/(\Gamma s_{\min})\).
The first-step identity gives
\[
        \|P_b-(R(H)/\Gamma)g\|_1\le K\varepsilon
\]
for every history ending in \(b\): before inversion the error
in each upper-set test is at most \(2\varepsilon/(\Gamma s_{\min})\).
If \(\sum g=0\), row normalization alone forces
\(\varepsilon\ge1/K\). Otherwise every row is within
\[
        K\varepsilon\left(1+\frac{\|g\|_1}{|\sum g|}\right)
\]
of the same normalized vector \(g/\sum g\), whether or not
that vector is positive. In particular the diameter of the
rows supplies a strictly positive lower bound on the best
uniform correction error in a genuine Markov model.

In the physical size window \([m,2m)\) there is also a quick
iid obstruction: if one type lies below two distinct maximal
types, their upper sets are disjoint singleton sets, so the
prescribed mass \(c/s(a)\) would have to dominate
\(c/s(b)+c/s(c)\), which is strictly larger. Thus no seam can
merge two different maxima below one type. A shared single
maximum, as in [Euler's physical diamond](https://app.slack.com/archives/C0CR5PHT4LR/p1797041995214859),
is compatible with the criterion; its contribution is kept by
the full Möbius inverse rather than by the disjoint-branch
approximation.
