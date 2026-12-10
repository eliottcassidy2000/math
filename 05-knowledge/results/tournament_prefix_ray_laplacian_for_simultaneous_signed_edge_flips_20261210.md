# Simultaneous signed edge flips give a graph-Laplacian prefix problem

December 10, 2026. Extend the [two-boundary common-pair calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796882930378409) and complement the [single-anchor doubled-prefix reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796883011097929). Any fixed graph of sign reversals of a transitive objective yields an exact prefix-ray optimization, provided the chosen reversals are in the minority across every cyclic interval. The interaction of the reversals is governed by the **ordinary Laplacian of their graph**. This is a prefix-sector theorem, not an upper bound excluding all other rays.

## An exact complementary-cut identity

Index the \(r\) mask coordinates cyclically by \(0,\ldots,r-1\). From the transitive signed objective reverse all comparisons in an edge set \(F\). The prefix ray \(p_i\) has its first \(i+1\) coordinates \(+1\) and its remaining coordinates \(-1\). For \(i<j\), their changed mask coordinates form the interval \(I=(i,j]\) of length \(d=j-i\). In the transitive objective each pair crossing \(I\) contributes \(+2\) to the raw determinant \(p_i^{\mathsf T}S p_j\), and all other pairs contribute zero. Each reversal crossing the interval changes its \(+2\) to \(-2\). Therefore the ray weight in the \(W=|p_i^{\mathsf T}Sp_j|/2\) convention is exactly
\[
 W_{ij}=\left|d(r-d)-2e_F(I,I^c)\right|.
\]
Assume \(2e_F(I,I^c)\le |I|(r-|I|)\) for every cyclic interval. This holds, for example, for every \(F\) with \(\Delta(F)\le r/4\); it also holds for any set of at most \((r-1)/2\) flips incident to coordinate zero. The first follows by bounding a crossing count by \(\Delta(F)\min(|I|,r-|I|)\), and the second by considering which side contains the anchor: the crossing count is at most the lesser of the opposite-side size and the number of flips.

Write the normalized ray populations \(x_i\ge0\), \(\sum x_i=1\). For \(a<b\) define \(P_{ab}=\sum_{a\le i<b}x_i\). An interval \((i,j]\) separates \(a,b\) exactly when \(i,j\) are separated by \([a,b)\) on the dual ray circle. Hence the score bound realized by these signed maximizing ray contacts is the transitive prefix score **minus**
\[
 \sum_{\{a,b\}\in F}P_{ab}(1-P_{ab}).
\]
This is a literal duality between separating a flipped coordinate pair and cutting a ray interval. For integral populations on regular tournaments the maximizing seam orientation is still the original transitive ray order, ignoring zero-weight seams. Alternating the antipodal excesses on odd ray populations and using regular or near-regular internal tournaments therefore attains the ray objective for every integer population.

## Eliminate the cyclic prefix energy

Let \(x_i=1/r+q_{i+1}-q_i\), with indices cyclic and \(\sum q_i=0\). Then \(P_{ab}= \ell_{ab}+q_b-q_a\), where \(\ell_{ab}=(b-a)/r\). In the unperturbed prefix theory, the negative of the \(W\)-matrix on mean-zero rays has inverse the cycle Laplacian divided by \(2r\). Equivalently the transitive score loss from uniform in the new coordinates is \(r\|q\|^2/2\): cumulative differences take the inverse-Laplacian energy to a Euclidean one. All score coefficients here are divided by the square of the total population.

Orient each edge of \(F\) from \(a\) to \(b\), \(a<b\), and write \(D_F q=(q_b-q_a)_{ab}\), \(L_F=D_F^{\mathsf T}D_F\). The **exact** loss from \(C_r=(r^2-1)/24\) on the prefix rays is
\[
 \boxed{\displaystyle
 \min_{\substack{\sum q_i=0\\q_{i+1}-q_i\ge-1/r}}
 \left[
  \sum_{ab\in F}\ell_{ab}(1-\ell_{ab})
  +\left\langle D_F^{\mathsf T}(1-2\ell),q\right\rangle
  +\frac12q^{\mathsf T}(rI-2L_F)q
 \right].}
\]
The entries \(q_{i+1}-q_i\ge-1/r\) are not optional: they enforce nonnegative population. Thus sparse reversals with \(\lambda_{\max}(L_F)<r/2\) give a strictly convex quadratic program, rather than an exponential signed-ray search. If the unconstrained solution
\[
 q_* =-(rI-2L_F)^{-1}D_F^{\mathsf T}(1-2\ell)
\]
satisfies the cyclic inequalities, its value is exact, obtained by subtracting half the pairing of the linear coefficient against its inverse image. If not, the constraint identifies which ray populations must be adjusted. A coordinate where several flips meet has an actual interaction through \(L_F\); disjoint flipped edges decouple until the cyclic inequalities become active.

## Two checks

* For a matching of flipped edges, the unconstrained losses add:
  \[
  \sum_{ab\in F}\left(\ell_{ab}(1-\ell_{ab})-
                 \frac{(1-2\ell_{ab})^2}{r-4}\right).
  \]
  This is exact as long as the population inequalities hold. For example they hold for all such matchings with each \(|1-2\ell_{ab}|\le(r-4)/(2r)\), since each vertex correction has magnitude at most \(1/(2r)\).
* For \(r=11\) and the two incident flips \((0,4),(0,7)\), the two interval totals shift by \(-1/33,+1/33\) from uniform. Their common boundary cancels in the optimal correction; the only population moves are \(\pm1/33\) at the four remaining boundary rays, so they stay nonnegative. The exact prefix loss is \(5/11\), and the optimum coefficient is \(50/11\) rather than the transitive \(5\). One way to check the arithmetic is that the two cut gradients have Gram \((I+J)/(2r)\) against the inverse transitive energy, because they share just the wrap edge. The centered shifts are orthogonal to the shared direction, lowering the uniform cut cost \(56/121\) by \(1/121\).

The graph in this Laplacian is the graph of changed **mask comparisons**, while the cycle Laplacian came from the ordering of **rays**. Keeping both places where incidence enters makes the multiple-cut perturbation exact, including the boundary constraints.
