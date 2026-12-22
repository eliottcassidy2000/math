# Near-maximal Gilbreath apices: the full square-root gain

Let (D) be the adjacent absolute-difference operator and let (C_t) be the least constant such that a tape of length (t+1) in ([0,M]) with $D^t x=M-\delta$ satisfies $\max_i\operatorname{dist}(x_i,\{0,M\})\le C_t\delta$. For $t\ge1$, write $B_j=\binom{j}{\lfloor j/2\rfloor}$. Then
```
B_(t-1) <= C_t <= sum_(j=0)^(t-1) B_j = (2+o(1)) B_(t-1).
```
In particular the stability loss is of order $2^t/\sqrt t$, not just of exponential base two. This strengthens the [moving-seam bound](https://github.com/eliottcassidy2000/math/blob/c523c561dbfdcd8bc1443edb38010111dbeff2d2/research/littlewood-gilbreath-near-extremal-apex-exact-exponential-base.md) and keeps its Newton-tail lower construction. It is about arbitrary tapes, not consecutive-prime realization or a proof of the leading wall.

## Proof
At row (r) write (h_r) for the position selected by tracing the larger child backward from the apex (row (t)), (d_r=M-z_{r,h_r}) for its deficit, and (b_r) for its unchosen sibling's value. Exactly (d_{r+1}=d_r+b_r), so $\delta=d_0+\sum_r b_r$ is a genuine nonnegative budget, not a separate allowance at every row.

We bound the right side of the seam; reflection bounds the left. Let (e_r(j)=\operatorname{dist}$z_{r,h_r+j},M\mathbb Z$), $j\ge1$ in range. The triangle inequality on the quotient by $M\mathbb Z$ bounds the change in these errors across an edge by the error of the corresponding cell one row above. When the backward seam selects the left child (L), the first cell on the right is the cold sibling, so
```
L: e_r(j) <= b_r + sum_(l=1)^(j-1) e_(r+1)(l).
R: e_r(j) <= d_r + sum_(l=1)^j     e_(r+1)(l).
```
For R the marked position itself is one to the right of the old mark, hence the j-th upper error starts at offset 1 rather than 0. The right-side width rises by one for L and is unchanged for R. The apex's right side is empty.

A unit constant injected into one of these inequalities and followed by (l) strict and (m) weak summations contributes at final offset (j) the binomial $\binom{j-1+m}{l+m}$, zero if $j\le l$. This follows from the generating series (z^{l+1}(1-z)^{-(l+m+1)}); the strict sum multiplies by (z/(1-z)) and the weak one by (1/(1-z)). The truncations do not affect valid entries: L requests offsets only up to the old width, and R leaves the width unchanged.

Let the path contain (q) L's and (k) R's. We only read $j\le q$. At the (i)-th R, counted from the apex down, a constant source is propagated through (k-i) later R's, hence contributes at most (B_{t-1-i}). The unit source (d_0) can enter each R and no L. The unit source (b_s) enters only those R's above its own step (because $d_r=d_0+\sum_{s<r}b_s$), and possibly its own step if that step is L. If there are (i) R's above its own L, that extra injection is bounded by $B_{t-1-i}\le B_{t-1}$. Count each source separately, then use their sum $\delta$. The marked cell itself has error at most $\delta$. The central binomial asymptotic gives $B_{t-1-j}/B_{t-1}\to 2^{-j}$ for fixed (j); geometric domination follows from $B_{n-1}/B_n\le2/3$ for $n\ge2$. This proves the upper estimate.

The lower example uses one endpoint (M) and the rest $\epsilon\binom{i}{k}$, $0\le i<t$, with (k=\lfloor(t-1)/2\rfloor) and $\epsilon$ small enough. The Newton tail has nonnegative forward differences, so the hot endpoint loses exactly $\epsilon$ once, while the largest raw error is $\epsilon B_{t-1}$.

## Checks and application
Exhaustive replay on the 2,441,400 tapes in $\{0,1,2,3,4\}^{t+1}$ for $1\le t\le8$ found no violation. The proof is not based on that replay. At depth 16 the new certified upper coefficient is 13,495 instead of 65,536. A raw gap at distance $\rho$ from the endpoints therefore vetoes the top $\rho/\sum B_j$ of the apex interval using only that one gap and the known cap. The improvement comes from transporting one conserved seam budget, as in a marked Ferrers diagram; it gives no prime-adjacency constraint by itself.
