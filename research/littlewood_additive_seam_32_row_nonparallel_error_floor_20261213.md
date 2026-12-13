# Failure directions improve unrestricted additive seam lower bounds

In a binary additive seam on $q=2^e$ rows, each address $x$ has an arbitrary linear functional $h_x$ on the address space. The comparison at $\{x,y\}$ fails when $(h_x+h_y)(x+y)\ne1$. This note concerns the number of failed comparisons with **no degree or translation-invariance assumption** on the assignment $x\mapsto h_x$.

**Theorem.** On 32 rows at least **36** comparisons fail. Consequently on every $q\ge32$ rows the failed fraction is at least $36/\binom{32}{2}=9/124$, strictly improving [the balanced-six-set lower bound $1/15$](https://github.com/eliottcassidy2000/math/commit/334a81715a135423a6a436ef26c6d5370370c7d0). This first bound was overtaken by a peer proof of exactly 48 at 32 rows. The final section uses that sharper result to improve the unrestricted 64-row lower bound.

## Use the equality shape, not just the local count

Work in $\mathbb F_2^5$. Write $B$ for the number of bad edges, and in each affine four-flat $H$ write $r_H$ for its number of bad edges and $P_H$ for its number of unordered pairs of bad edges in different directions. The proof on 16 rows gives $r_H\ge8$, and its [equality classification](https://github.com/eliottcassidy2000/translations/commit/00077689a53fed6995b46ee65c912c95d6c42a2a) gives $P_H=0$ when $r_H=8$: all eight edges then share one direction. The restriction to an affine flat translates its addresses and restricts the row covectors, so the same theorem applies to each flat.

Assume for contradiction that $B\le35$. Whenever $9\le r_H\le35$, $\binom{r_H}{2}\le36(r_H-8)$, since $r^2-73r+576=(r-9)(r-64)\le0$ in that range. The equality case at eight therefore gives a uniform inequality
\[
 P_H\le36(r_H-8).
\]
There are 62 affine four-flats. Each bad edge lies in fifteen of them: fifteen nonzero linear functionals vanish on its direction, and each determines the unique corresponding affine flat through it. Any two edges of different directions lie together in at least three affine four-flats, since their endpoints have affine span of dimension at most three. If $P$ is the total number of nonparallel bad pairs, summing gives
\[
  3P\le \sum_H P_H\le36(15B-496).
\]
Already $r_H\ge8$ implies $B\ge34$. A direction contains at most sixteen edges. If their direction counts are $b_d$, then $P=(B^2-\sum_d b_d^2)/2$; maximizing that sum of squares fills the bins up to capacity before using a new one, since moving between two nonfull occupied bins towards the larger cannot decrease it. At $B=34$ the concentration $16+16+2$ gives $P\ge320$, contradicting $3P\le504$. At $B=35$ the concentration $16+16+3$ gives $P\ge352$, contradicting $3P\le1044$. Hence $B\ge36$.

For higher dimension, apply the same bound in every affine five-flat. A uniformly chosen such flat contains each unordered pair with the same probability, so the global density is at least $9/124$. This argument gives a strict macroscopic floor for arbitrary nonlinear maps; it neither proves that the pullback is globally optimal nor constructs a mixed prime register.


## From the sharp 32-row classification to 64 rows

The [subsequent exact 32-row theorem](https://github.com/eliottcassidy2000/math/blob/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111/05-knowledge/results/additive-seam-unrestricted-sharp-error-thirty-two-rows.md) improves the local lower bound above to 48, with all optimal bad comparisons lying within cosets of one two-dimensional address plane. In particular their directions belong to that plane. Use this local equality property to prove the new bound **at least 197 bad comparisons on 64 rows**, and hence a uniform fraction at least **$197/2016$** on every $q\ge64$.

Work in $\mathbb F_2^6$. There are 126 affine five-flats, and each edge lies in 31 of them. If $B$ is the number of bad edges, the total excess above 48 on these flats is $31B-6048$. It is nonnegative, so $B\ge196$. Assume $B=196$; the total excess is 28, so each flat contains at most 76 bad edges.

Let $T_H$ count unordered triples of bad edges in a flat with linearly independent directions. At 48 bad edges it is zero by the equality theorem. For $49\le r_H\le76$ we have
\[
 T_H\le\binom{r_H}{3}\le \binom{49}{3}(r_H-48).
\]
The last inequality follows from convexity of the cubic binomial expression on this interval: subtract the line on the right and check both endpoints. Therefore $\sum_H T_H\le18424\cdot28=515872$.

In the entire board, a direction has at most 32 bad edges and a two-dimensional span of directions has at most $3\cdot32=96$. After picking the first bad edge, there are at least $B-32$ choices of a different direction, and then at least $B-96$ choices outside their span. This gives at least $B(B-32)(B-96)/6>535733$ unordered independent triples at $B=196$. The at most six endpoints of each triple span an affine subspace of dimension at most five, so each is counted in at least one $T_H$. This contradicts the preceding sum bound.

Finally average over affine six-flats in every larger dimension. This improves the density guarantee obtained by averaging 32 rows alone, $48/496=3/31$. The pullback still gives 224 bad edges at 64, and the unrestricted optimum in that dimension is not known from these arguments.
