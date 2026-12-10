# Prescribed power growth with a nontrivial real scaling limit
December 10, 2026. The [asymptotically unique full-interval construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796889853445539) and [full profinite limit](thin_haar_forest_full_profinite_uniform_truncation_limit_20261210.md) leave freedom in how fast the coefficients activate. That freedom can change the *real scaling profile*, even at a fixed growth exponent and in every fixed congruence class.

Fix any one of the dominant-cover constructions with exact exponent \(0<\sigma\le1\) and reciprocal degrees \(w_i=1/e_i\) satisfying \(w_i\ge\sum_{j>i}w_j\). Choose prime unit weights as in the uniqueness construction, and let \(A_i\) be the resulting positive coefficients in increasing activation order. They can be chosen so that, with \(H_r(X)\) the count of distinct positive hits in a fixed residue class \(r\bmod m\),
\[
 \boxed{\displaystyle
 \frac{H_r(t A_i)}{H_r(A_i-1)}
       \longrightarrow t^\sigma+(t-1)_+^\sigma
       \qquad (t>0).
 }
\]
In particular the count is not regularly varying. Even just \(H_r(2X)/H_r(X)\) has the entire interval \([2^\sigma,2^\sigma+1]\) among its accumulation values. All local universality and limiting Haar properties of the weighted cover are unchanged.

## Separate activation from the finite-head asymptotic

For a fixed prefix \(i-1\), the count of its nonnegative tuples up to \(Y\) is asymptotic to \(V_{i-1}Y^{\sigma_{i-1}}\), where \(\sigma_{i-1}=\sum_{j<i}w_j\) and \(V_{i-1}>0\) is the real sublevel volume. This follows by the anisotropic scaling \(x_j=Y^{w_j}u_j\) and Riemann sums in the resulting fixed bounded region. In a fixed output class \(r\bmod m\), the same asymptotic is multiplied by the probability of that class under the uniform residue inputs for the prefix. One proves this by taking the Riemann sum in each of its finitely many input residue classes. If no input class feeds the target, that count is zero instead.

When choosing \(A_i\), require \(A_i/A_{i-1}\to\infty\), and take it sufficiently large that all the prefix Riemann-sum relative errors for moduli \(m\le i\) and nonzero feeding fractions are at most \(1/i\) whenever \(Y\ge A_i/i\). This is a finite collection of constraints on a fixed prefix. Require at the same time the [collision thresholds](https://app.slack.com/archives/C0CR5PHT4LR/p1796889853445539) that make off-diagonal pairs \(o\) of the total tuples on every activation stage. All these requirements only lower-bound the next coefficient; a new prime unit weight can still be chosen arbitrarily large. At every fixed \(m\), the prefix feeding fractions tend to \(1/m\) by the full profinite-limit theorem, so the displayed congruence asymptotics have positive main terms eventually.

Now fix \(t>0\). For large \(i\), \(A_{i+1}>t A_i\) and \(2^{e_i}>t\). The new input \(x_i\) can therefore be only 0 or 1, and no later input contributes. If \(t<1\), only the old prefix contributes; if \(t>1\), add the old prefix count at \((t-1)A_i\) in the class \(r-A_i\bmod m\). At \(t=1\) the new input contributes at most one tuple. Divide by the old count at \(A_i-1\), and use the prefix asymptotics and \(\sigma_{i-1}\to\sigma\). This yields the boxed formula for tuples. The bounded residue class count is asymptotically a positive fixed fraction of the total, so the global \(o\)-collision error is also negligible in that class. This gives the formula for distinct hits.

Finally put \(X=t A_i\) with \(1/2\le t\le1\). The scaling formula makes \(H_r(2X)/H_r(X)\) converge along each such sequence to \(2^\sigma+(2-1/t)^\sigma\). These limits fill the indicated interval. Thus the same local laws, exact integer exponent, and asymptotic uniqueness still do not determine the real scaling shape.
