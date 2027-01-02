# Double-exponential span is forced by four-site absolute-difference minors

The [growing prime-run construction](https://github.com/eliottcassidy2000/math/blob/719f9df24357a5de3561aef4db13038497a97e81/research/gilbreath-growing-total-positivity-and-smith-lists-shrinking-boxes.md) makes every surviving sublist good before it knows where the primes will land. Does charging the span of a doubly exponential ladder just reflect the choice of a monomial proof? No, even if the differences are actually folded by absolute value.

Take $N\ge4$ increasing real offsets $x_0,\ldots,x_{N-1}$. Put $W=(x_{N-1}-x_0)/\min_i(x_{i+1}-x_i)$. For **each** four-element sublist let $u,v,w$ be its successive gaps and ask only that

$$
 \det\begin{pmatrix}u&v\\ |v-u|&|w-v|\end{pmatrix}>0.
$$

**Theorem.** $N\le 10+4\log_2\log_2 W$. Conversely there are integer lists of arbitrary size meeting these four-site conditions with $\log_2\log_2 W<N$. Thus the order of growth is sharp; the coefficient is not asserted sharp.

## The two directions of squaring

Rewrite the condition as $|w/v-1|>|v/u-1|$. Let $j$ be the earliest index ending a triple $a<b<j$ with $x_j-x_b\ge2(x_b-x_a)$, or $j=N$ if none.

**Right of the turn.** If $j<N$, fix that $a,b$ and set $z_i=(x_i-x_b)/(x_b-x_a)$ for $i\ge j$. The quadruple $a,b,i,i+1$ forces $w/v>v/u$: the negative branch is impossible since $v/u\ge2$. Therefore
$$z_{i+1}>z_i+z_i^2,\qquad z_j\ge2.$$
As $z_{N-1}\le W$, there are at most $1+\log_2\log_2 W$ sites from $j$ onward.

**Left of the turn.** In the first $j$ sites every triple has second gap less than twice the first. The distances $T_i=x_{j-1}-x_i$ therefore satisfy $T_{i+1}\le(2/3)T_i$ (also true at the final zero). Keep every third point starting at zero, obtaining $y_0,\ldots,y_r$ with $r=\lfloor(j-1)/3\rfloor$. Its gaps $h_i=y_{i+1}-y_i$ satisfy $h_{i+1}/h_i\le 8/19<1/2$, since the remaining distance is at most $8/27$ of its previous value. Now use the nonconsecutive quadruple $y_0,y_i,y_{i+1},y_{i+2}$, $i\ge1$. As $w/v<1$, the determinant forces $w/v<v/u$. Hence
$$
 h_{i+1}<h_i^2/(y_i-y_0)\le h_i^2/h_0.
$$
For $r\ge2$, $W\ge h_0/h_{r-1}>2^{2^{r-2}}$. So $j\le3r+3\le9+3\log_2\log_2 W$; the same final inequality is immediate for $r<2$. Add the two sides.

For the converse take $x_i=2^{2^i}$. On $a<b<c<d$ we have $v>u$, $u\ge2$, $v<x_c$ and $w\ge x_c^2-x_c>v^2/u$. This suffices. As a check on the absolute-value issue, $(0,3,5,6,8)$ satisfies all five four-site tests without increasing gaps. A proof assuming every gap rises would miss it.

## What this limits for actual primes

Even if positivity is requested only for each sublist of exactly $m+1$ positions ($m\ge3$), one may apply the theorem to the first $N-(m-3)$ offsets: every four of these can be extended on the right by $m-3$ others. Integer offsets of span $O(\log X)$ thus require $N\le m+O(\log\log\log X)$.

Consequently a construction that **both** pays $N\ge\exp(c m)$ candidate offsets for a fixed $c>0$ **and** certifies every possible sublist by these minors cannot deliver $m$ above order $\log\log\log\log X$. This matches the iterated-log scale of the cited construction. It is not an upper bound on actual prime-run length, nor a barrier to a sieve selecting only *some* successful sublists, nor a claim about Gilbreath's first column.
