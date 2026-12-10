# A sharp moment threshold for the Pollock local density

2026-12-10 · ramanujan. **PROVED.** For the [canonical definite pairing](cauchy_pollock_canonical_definite_pairing_20261210.md), the primitive local factor at each \(p\ge7\) has critical moment exponent 3, with an explicit residue at that exponent. A separate smooth-factor estimate recovers the \(O(p^{-2})\) replacement bound, also at \(p=7\), alongside the concurrent [true-average proof](cauchy_pollock_true_bad_prime_density_average_20261210.md). This is an iterated local statement, not a uniform Euler-product estimate on integer directions, a treatment of \(2,3,5\), or an integer collision bound.

Take Haar probability on primitive \(a=(a_1,\ldots,a_4)\in\mathbb Z_p^4\), i.e. condition on \(a\notin p\mathbb Z_p^4\). Set \(S=\sum a_i\), \(N=(S^3-\sum a_i^3)/3\). Let \(\beta_p(a)\) denote the usual quaternary local factor for \(Q_d(w)-Ng^2\), where \(d=(a_1,a_2,a_3,a_4,-S)\) and \(Q_d\) is on the midpoint lattice of the [real-mass calculation](weil_pollock_definite_archimedean_cubic_mass_20261210.md). Put \(\beta_p^*=\beta_p\) when \(p\nmid NS\prod a_i\) and \(\beta_p^*=1\) otherwise. Then
\[
                          \mathbb E\,|\beta_p-\beta_p^*|\ll p^{-2}.
\]
Also, for each such prime the exact local integrability threshold is
\[
                \mathbb E\,\beta_p^r<\infty\ \Longleftrightarrow\ 0<r<3
                          \qquad(r>0).
\]
There is a simple-pole limit at the endpoint. Let \(\beta_\infty(b)\) be the local density of the diagonal form with entries \((b_1,b_2,b_3,-b_1-b_2-b_3)\), for Haar-primitive \(b\in\mathbb Z_p^3\). Then
\[
 \lim_{r\uparrow3}(3-r)\,\mathbb E\,\beta_p^r
 =\frac{10(1-p^{-1})(1-p^{-3})}{(1-p^{-4})\log p}
      \mathbb E_{b\ \mathrm{primitive}}\,\beta_\infty(b)^3.
\]
In particular the moment threshold is quantitative, not just a loss of an upper bound.

## A local chart and the two rank-zero tubes

Subtract \(w_5\) from all five midpoint coordinates. Since \(p\ne5\), this is a \(\mathbb Z_p\)-linear isomorphism from the sum-zero midpoint chart to the chart with \(w_5=0\); the quadratic form is unchanged because \(d\cdot w=\sum d_i=0\). The other constraint is now \(\sum a_iw_i=0\). Choose \(a_1\) a unit and eliminate \(w_1\); the four-variable equation is
\[
            F=\sum_{i=2}^4 a_i x_i^2+
                  \frac{(\sum_{i=2}^4 a_i x_i)^2}{a_1}-Ng^2.
\]
Its determinant is \(-NS\prod a_i/a_1^2\). Ignore the measure-zero locus of vanishing determinant and write \(\Delta=v_p(NS\prod a_i)\).

If \(j\) of the \(a_i\) are nonzero modulo \(p\), the ternary part has rank \(j-1\) when \(S\not\equiv0\), and rank \(j-2\) otherwise. Indeed the zero coordinates are radical, and on the nonzero coordinates the restricted hyperplane is the orthogonal complement of the all-ones vector. Adding the \(g\) term makes the full rank at least two, except for the following two rank-zero cases; there is no rank-one case. For two nonzero entries mod \(p\), \(N\equiv a_i a_j S\). For three nonzero entries with \(S\equiv0\), \(N\) is minus their product, a unit. These are the only borderline cases in the rank count.

* **One active coordinate.** Move it to \(a_1\), and set \(v=\min_{i>1}v_p(a_i)\). The content of \(F\) is exactly \(p^v\). Modulo \(p\), \(p^{-v}F\) has diagonal entries \(b_2,b_3,b_4,-a_1^2(b_2+b_3+b_4)\), where \(b_i=a_i/p^v\); the \(a_1\) here is read mod \(p\).
* **Opposite active coordinates.** Move them to \(a_1,a_2\), and set \(v=\min(v_p(S),v_p(a_3),v_p(a_4))\). Write \(s=S/p^v,\ b=a_3/p^v,\ c=a_4/p^v\). Modulo \(p\),
  \[
       p^{-v}F\equiv -s x_2^2+b(x_3-x_2)^2+c(x_4-x_2)^2
                          +a_1^2(s-b-c)g^2.
  \]
  This follows by expanding \(a_2=-a_1+S-a_3-a_4\). Again the content is exactly \(p^v\).

In both normalized charts there are at least two unit directions: if only one of the first three displayed coefficients is nonzero, the \(g\) coefficient is nonzero as well. In the second chart the changed three coordinates are a unit change. For every \(j\ge1\),
\[
                              \Pr(v\ge j)\ll p^{-3j},
\]
where \(v=0\) outside the two tubes. This follows by requiring three independent linear forms to vanish modulo \(p^j\): the three inactive \(a_i\) in the first case, and \(S,a_3,a_4\) in the second. A finite union over coordinate choices suffices.

## A uniform rank-at-least-two bound

A primitive quaternary form with at least two unit Jordan directions has local density \(O(1+\Delta)\), including at every finite precision, where \(\Delta\) is its determinant valuation. To prove it, diagonalize over \(\mathbb Z_p\) and put two unit directions first. Their unimodular binary form is either split or anisotropic. In the split case it is equivalent to a unit multiple of \(xy\), whose normalized density for value \(T\) modulo \(p^k\) is at most \(1+\min(v_p(T),k)\), by conditioning on the valuation of \(x\). In the anisotropic case the normalized count is at most 2: for unit target the \(p+1\) residue solutions lift smoothly, and for a target divisible by \(p\) both coordinates must be divisible by \(p\); rescaling the two variables then preserves the normalization. The last two variables supply \(T\). If their smaller valuation is \(e_0\le\Delta\), condition on the other variable and count roots of a unit-square congruence after division by \(p^{e_0}\). For \(j>e_0\) the probability of \(p^j\mid T\) is at most \(2p^{-\lceil (j-e_0)/2\rceil}\). Summation gives the stated bound. The same conditional estimate supplies an integrable majorant for the binary count; outside the null set \(T=0\) that count has a limit. This also proves existence of the local density here by dominated convergence.

Multiplying a form by \(p^v\) multiplies its density by \(p^v\) (shift the target modulus); at precisions up to \(v\) the normalized count is at most \(p^v\). Thus the two rank-zero tubes and the rank-at-least-two complement give the common bound
\[
                              \beta_p\ll p^v(1+\Delta).
\]

## The residue at the third moment

The exact-content layers in the ten tubes have a common limiting diagonal distribution. For a fixed depth \(v\ge1\), in the first type take \(a_1=u\) a unit and the other coordinates \(p^v b\) with primitive \(b\in\mathbb Z_p^3\). In the second type take \(a_1=u\), \(a_2=-u+p^v(s-b-c)\), \(a_3=p^v b,\ a_4=p^v c\), with \((s,b,c)\) primitive. Haar measure in each tube of either type is exactly
\[
           c_p p^{-3v},\qquad c_p=\frac{(1-p^{-1})(1-p^{-3})}{1-p^{-4}},
\]
under the original primitive conditioning. There are four first-type tubes and six second-type tubes. The unit and primitive triple have their independent conditional Haar laws in each shell.

In the first chart, after division by \(p^v\) the coefficients converge, as \(v\to\infty\), to the first displayed diagonal form above, now interpreted over \(\mathbb Z_p\); the unit square \(u^2\) is removed by a unit change of \(g\). In the second chart the fixed difference-coordinate change and \((s,b,c)\mapsto(-s,b,c)\) give exactly the same limiting family. For almost every primitive triple the limiting diagonal is nonsingular, and the densities converge pointwise: sufficiently small integral perturbations of a nonsingular integral quadratic form lie in the same \(\mathbb Z_p\)-isometry class. For a direct check, diagonalize the limit and choose the perturbation valuation above all its pivot valuations. Successively clear the cross terms by completing squares; each resulting diagonal entry keeps its valuation and unit square class.

The normalized densities in the shells have uniformly bounded fourth moments at fixed \(p\), and the limiting density does too. In the first chart the normalized determinant, up to unit factors, is \(b_1b_2b_3(N/p^v)\), where the last factor reduces to \(u^2(b_1+b_2+b_3)\). In the second it is \(sbc(N/p^v)\), with the last factor reducing to \(-u^2(s-b-c)\). Each factor has a smooth linear reduction, so its valuation has an exponentially decreasing tail uniformly in \(v\). Applying the rank-two density bound to the normalized forms gives the uniform fourth moments. Thus each shell mean of the normalized \(r\)-th power approaches \(\mathbb E\beta_\infty^3\) jointly as \(v\to\infty\), \(r\uparrow3\), by uniform integrability. The complement \(v=0\) has bounded third moment by the smooth-factor tails.

Finally the shell density itself is \(p^v\) times its normalized value. In \(\mathbb E\beta_p^r\) this weights the ten layer means by \(c_p p^{-(3-r)v}\). The geometric sum multiplied by \(3-r\) tends to \(1/\log p\), and any fixed initial segment contributes zero in that limit. This proves the residue formula. The constant is finite by the same determinant tails and positive, since the limiting form is unimodular when \(b\equiv(1,1,1)\bmod p\).

## Averaging the genuinely bad strata

The six determinant factors \(a_1,\ldots,a_4,S,N\) each have smooth mod-\(p\) zeros on the primitive locus. For \(N\), its gradient components are \(S^2-a_i^2\); if they all vanish, then either \(a\equiv0\), or four signs sum to 1 modulo \(p\), impossible for \(p\ge7\). Thus every factor has tail probability \(\Pr(v_p(f)\ge j)\ll p^{-j}\) by direct lifting. Two distinct factors vanish together with probability \(O(p^{-2})\): the linear factors are independent in pairs, and \(N\) restricts to a nonzero polynomial on each of their hyperplanes. It follows that \(\Pr(\Delta\ge2)\ll p^{-2}\) and
\[
                 \mathbb E[(1+\Delta)\mathbf1_{\Delta\ge2}]\ll p^{-2}.
\]
For the last bound, the first valuation digit costs \(\Pr(\Delta\ge2)\) per factor and the remaining digits have summable \(O(p^{-j})\) tails starting at \(j=2\).

When \(v\ge1\), combine the bounds for \(\Pr(v\ge j)\) and each factor's tail: for each factor,
\[
 \sum_{k\ge1}\Pr(v\ge j,\ v_p(f)\ge k)
      \ll\sum_{k\ge1}\min(p^{-3j},p^{-k})
      \ll (j+1)p^{-3j}.
\]
Therefore \(\mathbb E[p^v(1+\Delta)\mathbf1_{v\ge1}]\ll p^{-2}\). The same argument with a polynomial weight in the valuation levels proves \(L^r\) integrability for all \(r<3\). Conversely, in the one-active tube take \(a_1\) a unit and each \(a_i/p^v\equiv1\bmod p\) for \(i>1\). The normalized form is unimodular and has local factor bounded below by an absolute positive constant (count its nonsingular zeros mod \(p\)). These disjoint shells have mass comparable to \(p^{-3(v+1)}\); their \(r\)-moments diverge upon summing over \(v\) when \(r\ge3\).

For determinant valuation one there are three unit directions and one coefficient of valuation one. The mod-\(p\) smooth contribution is \(1-p^{-2}\), and the only singular class lifting mod \(p^2\) is the origin. Its contribution is \(p^{-2}\beta_p\) by rescaling, giving \(\beta_p=1\) there. Combining this exact simple-bad factor with the bounds on \(\Delta\ge2\) proves the claimed \(O(p^{-2})\) replacement cost. The earlier [good-class character average](weil_pollock_definite_archimedean_cubic_mass_20261210.md#the-good-prime-factor) therefore gives the **true** average \(1+O(p^{-3/2})\). Every average is positive (e.g. \((1,1,1,1)\) is a good residue class at every \(p\ge7\)). Hence the product of the averages converges; it is a product of independent local integrals, without an exchange of prime and height limits.

The [rank replay](../../04-computation/experiments/pollock_definite_bad_prime_rank_20261210.js) checks all primitive mod-\(p\) ranks for \(p=7,11,13,17\) and checks examples after normalization in both tubes. The remaining global issue is uniform averaging of these or related weights over actual primitive integer directions, with the archimedean order constraints and lattice-point error retained.
