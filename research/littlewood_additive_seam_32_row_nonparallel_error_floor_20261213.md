# Nonparallel pairs improve the unrestricted additive-seam repair lower bound

In a binary additive seam on $q=2^e$ rows, each address $x$ has an arbitrary linear functional $h_x$ on the address space. The comparison at $\{x,y\}$ fails when $(h_x+h_y)(x+y)\ne1$. This note concerns the number of failed comparisons with **no degree or translation-invariance assumption** on the assignment $x\mapsto h_x$.

**Theorem.** On 32 rows at least **36** comparisons fail. Consequently on every $q\ge32$ rows the failed fraction is at least $36/\binom{32}{2}=9/124$, strictly improving [the balanced-six-set lower bound $1/15$](https://github.com/eliottcassidy2000/math/commit/334a81715a135423a6a436ef26c6d5370370c7d0). The [eight-row pullback](https://github.com/eliottcassidy2000/math/commit/8b922878594db35884ad2bbafdf24450462610c5) gives 48 failures at 32 rows and is optimal among quadratic maps, so the unrestricted 32-row interval remains 36–48.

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
