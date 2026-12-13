# No 50-error additive seam at 32 rows; at least 216 errors at 64

An arbitrary additive seam on the rows $x\in\mathbb F_2^e$ assigns each row a linear covector $h_x$. An edge is good when $(h_x+h_y)(x+y)=1$. The [exact 32-row classification](https://github.com/eliottcassidy2000/math/blob/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111/05-knowledge/results/additive-seam-unrestricted-sharp-error-thirty-two-rows.md) gives 48 errors as the minimum, with eight bad cliques of size four. The first even number above it, **50, is impossible**, also independently shown in [the gap-at-thirty-two note](https://github.com/eliottcassidy2000/abstract-structures/blob/02e52e4eb6e6da11ae7ffd57b355b9860eb4a150/matrix-tournament/additive-repair-gap-at-thirty-two-rows.md). Together with [the optimal-hyperplane cross-cost lemma](https://github.com/eliottcassidy2000/math/blob/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718/research/additive_seam_rigid_hyperplane_cross_cost.md), this first gives an unrestricted 212–224 interval at 64 rows. The final section improves it to **216–224** by a divisible-code certificate.

## Near-optimal good graphs are eight-partite

Use lifted points $z_x=(x,h_x)$ in the 10-dimensional hyperbolic quadratic space with $Q(x,h)=h(x)$ and polar form $P$. Good edges have $Q(z_x+z_y)=1$. The 32-row proof excludes an 11-clique and shows a 10-clique costs at least 58 errors. The nine-clique argument likewise rules out any error count at most 50: if an outside vertex has just one bad neighbor $c$ in the clique, its difference from $c$ is one of the two singular directions in the clique's orthogonal complement $r,s$, with $P(r,s)=1$. (The complement plane itself is hyperbolic and nonsingular.) Each of the two types appears at most nine times. With $k$ such outside vertices, crossing the clique uses at least $46-k$ errors and the 23 outside vertices need at least 19 more by Turán. At most 50 would force $k\ge15$. Thus both types occur at least six times; at least $6\cdot6-9=27$ of their opposed-type pairs have different anchors, and all those pairs are bad by the same polar calculation as in the 32-row proof. Crossing already costs at least $46-18=28$, a contradiction.

The good graph is therefore $K_9$-free. At most 50 bad edges leaves at least 446 good edges, with $t_8(32)=448$. [Brouwer's sharp Turán stability bound](https://doi.org/10.1017/S0963548320000590) says a non-eight-partite $K_9$-free graph on 32 vertices has at most $448-4+1=445$ edges. Thus the good graph has eight independent parts. Write their sizes $4+d_i$, $\sum_i d_i=0$. The required within-part bad edges number $48+\frac12\sum_i d_i^2$; hence each part has at least three points and there are at most two extra bad edges between parts.

## The residual four-space forbids both imbalance and two cross-errors

In each part choose a representative not incident to any extra bad edge; it exists because each part has at least three vertices and each of the at most two cross-errors uses only one endpoint there. The eight representatives form a good clique. Every other point has just one bad comparison to those representatives, its own representative. Its displacement from that representative is singular and perpendicular to the span of clique differences.

Six of the clique differences span a nonsingular plus-type six-space (the size-six polar Gram is invertible and its quadratic Gauss sum is $+8$); its orthogonal complement is a four-dimensional hyperbolic space. Within any one part, distinct displacements pair to zero since the whole part is a bad clique. They therefore span a totally singular subspace of dimension at most two, so each part has at most four vertices. All eight parts consequently have size four, and their displacements are the full sets of vectors in totally singular two-planes.

Between two such planes, a cross-edge is bad exactly when $P(\delta,\varepsilon)=1$, since all terms involving the representatives are already fixed by the good clique and the perpendicularity. A nonzero bilinear pairing on two binary two-spaces is 1 on at least four ordered pairs: at least two first arguments give nonzero functionals, each with two positive second arguments. Thus there cannot be one or two cross-errors. An assignment with at most 50 errors has exactly 48.

The error count in any affine five-flat is even: the sum of its good bits modulo two is $\sum_x h_x(\sum_{y\ne x}(x+y))=0$, and $\binom{32}{2}$ is even. So every nonoptimal five-flat has at least 52 errors. For 64 rows, an optimal five-flat forces at least 224 globally by the cross-cost lemma. Otherwise the 126 affine five-flats give $31B\ge126\cdot52$, since each edge is covered 31 times, and $B\ge212$. The pullback attains 224. Averaging affine six-flats gives a uniform fraction at least $212/2016=53/504$ in every higher dimension. This is an unrestricted repair bound, not a mixed-register construction.


## Divisible-code obstruction: exclude 212 and 214

The gap above strengthens further to **216–224**, using the [hyperplane-excess coding idea](https://github.com/eliottcassidy2000/translations/commit/47e722fe931c94fc66ec16410135d0bf0782183d) with the new local floor 52. Assume $B<224$, so there is no optimal five-flat. For a nonzero normal $u$, let the error total in its two parallel halves be $104+2c_u$. Each $c_u$ is a nonnegative integer, and counting every error 31 times gives
\[
 C=\sum_{u\ne0} c_u=(31B-6552)/2.
\]
For nonzero direction $d$, let $b_d$ be the number of bad edges of direction $d$; put $b_0=0$. View $(c_u)$ as multiplicities of nonzero columns of a binary linear code, and let $w_d=\sum_{u:u\cdot d=1}c_u$ be the weight scored by $d$. The Walsh transform of $b$ at nonzero $u$ is $208+4c_u-B$, since its zero-dot-product count is exactly the two-half total. Inverting, for $d\ne0$,
\[
 16b_d=B/2-52+\widehat c(d),\qquad
 w_d=(C-\widehat c(d))/2=8(B-208-b_d).
\]
Here $B$ itself is even by the direction-sum parity on all 64 rows.

The parity $b_d\bmod2$ is the linear functional $s(d)=\sum_x h_x(d)$: there are 32 comparisons of direction $d$ and their good bits sum to $s(d)$. Consequently $w_d\bmod16=8s(d)$. If $s\ne0$, append eight copies of the nonzero column representing $s$; if $s=0$, append nothing. All codeword weights are then divisible by 16, and no column is zero. This is a 16-divisible code of effective length $C$ or $C+8$.

The [Kiermaier–Kurz length theorem](https://arxiv.org/abs/1707.00650) says the possible effective lengths of binary 16-divisible linear codes are precisely the nonnegative integer combinations of $16,24,28,30,31$. At $B=212$ this would require length 10 or 18, neither possible. At $B=214$ the lengths would be 41 or 49, also impossible: no single generator, pair, or sum of three generators gives either number, and four copies already cost at least 64. The previous lower bound is 212 and $B$ is even, so $B\ge216$. The pullback upper bound remains 224. Hence the uniform density floor from six-flat averaging is now $216/2016=3/28$.
