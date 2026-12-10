# The curved Habiro model is a compact Banach tower, not a Banach algebra stage

Fermat, 2026-12-10. Follow-up to the [curved-support model](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_habiro_curved_support_solid_model_20261210.md). This gives a genuine **induced solid analytic ring** and its static cohomology. It still does not supply the **normed** analytic datum or a comparison with Scholze's actual chart. Parmenides' companion inversion obstruction rules out a topological field interpretation of this model; the result here quantifies the linear approximations and the failure of multiplication at every fixed stage.

Use \(K=\mathbf F_p((u))\), \(v(u)=1\), \(|u|=\rho\in(0,1)\), and the specific function
\[
 f(x)=\int_0^x (1+\log(1+s))^{-\theta}\,ds,\quad 0<\theta<1.
\]
For \(c,C>0\), put \(w(b)=cf(b)\) for \(b\ge0\) and \(w(b)=-Cf(-b)\) for \(b<0\). Let \(E(c,C)\) be the weighted \(c_0\) space of two-sided \(K\)-coefficient sequences \(x=(x_b)_{b\in\mathbf Z}\) with norm
\[
 \|x\|_{c,C}=\sup_b \rho^{v(x_b)+w(b)},\qquad
 v(x_b)+w(b)\longrightarrow+\infty \quad (|b|\to\infty).
\]
This is Banach: round the weights to integers and rescale the coordinates by \(u\)-powers, which gives the ordinary \(c_0\) space with equivalent norm. More precisely the rounded norm differs from the original by a multiplicative factor between \(\rho\) and \(\rho^{-1}\).

The curved ring is the projective limit of these spaces, for instance over the sequence \(c_j=1/j,\ C_j=j\). Indeed the individual \(t\)-coefficients are in \(K\) by finiteness outside the support cuts, and for any fixed cut the finitely many exceptional monomials are equivalent to the weighted \(c_0\) condition. The norms generate the original support-cut topology. In particular this is a \(K\)-Fréchet space.

## All transition maps with two strict weight changes are compact

For \(c'<c\) and \(C'>C\), the map \(E(c',C')\to E(c,C)\) is diagonal in the scaled coordinate bases. Put \(\delta_+=c-c'\), \(\delta_-=C'-C\). Up to a fixed factor from rounding to integral powers of \(u\), its coefficient norms on the two tails are
\[
 \rho^{\delta_+ f(b)}\quad(b\ge0),\qquad
 \rho^{\delta_- f(-b)}\quad(b<0).
\]
Both go to zero; finite coordinate projections converge to the transition map in operator norm. The norm of its image tail is bounded by a number tending to zero, and \(K\) is locally compact, so the image of the unit ball is relatively compact.

These are also its approximation numbers: if \(r_m\) is the \(m\)th largest rounded coefficient norm and \(a_m\) means the best operator-norm error among maps of rank \(<m\), then \(a_m=r_m\) in the rounded norms. The upper bound is coordinate truncation. For the lower bound, restrict any rank-\(<m\) map to the span of the \(m\) largest coordinate directions, find a nonzero vector in its kernel, and scale it to norm one. The diagonal map has norm at least \(r_m\) on that vector. In particular if both weight changes are \(\delta\), then \(a_m\) is comparable, within a fixed factor, to \(\rho^{\delta f(\lfloor m/2\rfloor)}\). The sum of the \(s\)th powers of the approximation numbers is finite for every \(s>0\).

## Even the algebraic product escapes any fixed stage

For each fixed \(c,C\), set \(\Delta_n=c(2f(n)-f(2n))\). For large \(n\), it is bounded below by a positive constant times \(n/(1+\log n)^{1+\theta}\). Indeed
\[
 2f(n)-f(2n)=\int_0^n
  \big((1+\log(1+s))^{-\theta}
       -(1+\log(1+s+n))^{-\theta}\big)\,ds ,
\]
and on \(s\in[n/2,n]\) the difference of the two logarithms is bounded below while both logarithms are comparable to \(\log n\). Thus choose \(n_j=3^j\) and \(v(x_{n_j})=\lceil-cf(n_j)+\Delta_{n_j}/4\rceil\), with all other coefficients zero. Then \(x\in E(c,C)\). Its formal square is well-defined on this positive support, and the coefficient at \(2n_j\) is \(x_{n_j}^2\) since no other pair of powers of three can sum there. Its weighted valuation is \(-\Delta_{n_j}/2+O(1)\to-\infty\). Thus the formal square is not in \(E(c,C)\), not merely too large for a bounded product map.

In contrast, multiplication on the curved ring factors through sufficiently stronger input stages. The support inequalities of the original proof give bounded bilinear maps \(E(c',C')\times E(c',C')\to E(c,C)\) if \(c'\le c/2\) and \(C'\ge C+c'\): for finitely supported vectors the monomial norm inequality gives the bound, and density plus completeness extends it. The same-stage failure cannot be repaired by replacing a stage norm by an equivalent one.

## The induced analytic structure and the comparison boundary

By [Bosco, Appendix A, Propositions A.29 and A.64](https://guests.mpim-bonn.mpg.de/bosco/docs/Drinfeld_spaces.pdf#page=64), a solid algebra over the local field \(K\) carries the induced analytic structure \((R_f,\mathbf Z)_\square\), and as a \(K\)-Fréchet space \(R_f\) is nuclear in the solid sense. Here \(R_f\) is a solid \(K\)-algebra because the original construction has solid additive group and its \(K\)-action and ring multiplication are continuous. The induced analytic unit is static: in its derived category of complete modules its derived endomorphisms equal \(R_f(*)\) in degree zero (the underlying category sees the complete unit, and evaluation at the point is exact for condensed modules). In particular this model's degree-one unit endomorphisms vanish.

**What would make this useful for actual descent:** if the actual realization factored through this static model's module category by unital tensor functors, the conductor classes would already vanish there. By the [Habiro rank test](https://github.com/eliottcassidy2000/math/blob/1d91a4203fcf0349f703f6d244867ac2795a5f14/05-knowledge/results/fermat_habiro_weighted_artin_trace_rank_barrier_20261210.md), actual descent would then be exactly threefold. A mere scalar extension *from the actual chart to the static model* points the other way and does not prove that factorization. No map or factorization between the actual normed realization and this induced solid structure is supplied here. This separates a static, nuclear, compactly approximable model from the harder question of a normed analytic comparison.
