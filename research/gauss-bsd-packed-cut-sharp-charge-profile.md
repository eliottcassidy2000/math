# Sharp charge profile for zero-field packed cuts

This extends [Neményi's equal-charge theorem](https://github.com/eliottcassidy2000/math/blob/baff7e2688e392eb01f4b5d25800217ef3d87d94/research/nemenyi-bsd-equal-charge-irregular-packed-cut-alternation.md), and Erdős's irregular packed-line construction. Scope: ordinary finite comparison model, not a mixed-family transfer or a BSD rank proof.

**Theorem.** Fix positive masses \(a_1,\ldots,a_n\) for ordered, strictly separated nonnegative compactly supported measures \(\mu_i\). With zero linear fields, minimize
\[
E(s)=\sum_{i<j}s_i s_j\iint (y-x)^{-2}\,d\mu_i(x)d\mu_j(y),\quad s_i\in\{\pm1\}.
\]
For \(n\ge3\), the two alternating words minimize for **every** placement and internal shape if and only if
\[
a_2=\cdots=a_{n-1}=M,\qquad a_1,a_n\le M.
\]
Under that condition they are the only minimizers. At \(n=2\) the two alternating words are always the only minimizers. In the packed-cut model each mass is occupancy times slack. Thus the interior must be flat for a shape-independent statement, but the ends may taper independently, including \((1,3,3,2)\). This does not rule out alternating winners for other profiles in a particular geometry.

**Normalize before taking interval differences.** Write \(\nu_i=\mu_i/a_i\). Apply the Laplace factorization \((y-x)^{-2}=\int_0^\infty t e^{-t(y-x)}dt\) to the probability measures. If \(A_i=\int e^{tx}d\nu_i\) and \(B_i=\int e^{-tx}d\nu_i\), then \(A_i\) strictly increases and \(B_i\) strictly decreases. With \(A_0=B_{n+1}=0\), the positive coefficients
\[
\theta_{\ell r}=\int_0^\infty t(A_\ell-A_{\ell-1})(B_r-B_{r+1})\,dt\quad(\ell<r)
\]
telescope to the normalized pair interaction. The expression to minimize, up to a constant, is
\[
\tfrac12\sum_{\ell<r}\theta_{\ell r}\bigl(\sum_{i=\ell}^r a_i s_i\bigr)^2.
\]

**All intervals at once.** In any interval the internal masses are \(M\); its two end masses \(u,v\) are at most \(M\). If the number of internal entries is even, their signed sum is \(0,\pm2M,\ldots\). With sum zero the minimum is \(|u-v|\), achieved by alternation. With nonzero sum the absolute value is at least \(2M-u-v\ge|u-v|\). If the number is odd, their sum is \(\pm M,\pm3M,\ldots\). For \(\pm M\), the best endpoint choice gives \(|M-u-v|\): this is at most \(M-|u-v|\) since \(u,v\le M\). Larger internal sums cannot improve it. Alternation reaches \(|M-u-v|\). Moreover any equal-neighbor join at \(i\) adds at least \(2a_i a_{i+1}\theta_{i,i+1}\), so strict uniqueness up to global reversal follows. Exhaustive comparison against each sign pattern on each interval for \(2\le n\le8\), integer \(1\le M\le5\), \(1\le a_1,a_n\le M\), gives 102,520 checks.

**Why no other profile is universally safe.** If the displayed condition fails, some consecutive triple has middle mass \(b\) smaller than an outer mass; by reflection write the masses as \(a,b,c\) with \(c>b\). Keep the second and third blocks fixed and separated, send the first to distance \(L\), and park all other blocks at consecutive distances of order \(L^2\) while preserving order. Writing \(W\) for the unnormalized interactions, \(L^2 W_{12}\to ab\) and \(L^2 W_{13}\to ac\) on the triple; every other interaction involving its first block is \(O(L^{-4})\). Flip just that first sign in the alternating pattern. The change is \(2(W_{12}-W_{13})+O(L^{-4})<0\) for sufficiently large \(L\). This works already for singleton swept intervals. For a numerical example with charges \((1,2,3)\) use \([0,1],[100,102],[103,106]\): the lower bound \(W_{13}\ge3/106^2\) exceeds the upper bound \(W_{12}\le2/99^2\).

**Translation.** The local three-block obstruction certifies failure of a universal statement, and every two-sided interior condition glues to a single global plateau. For arithmetic applications one would still have to identify the actual supported object, show its extracted fields vanish or control them, and justify the manuscript's transfer to a saturated endpoint. The condition concerns relative placement and normalized pair comparisons, not an asserted elliptic-rank identity.
