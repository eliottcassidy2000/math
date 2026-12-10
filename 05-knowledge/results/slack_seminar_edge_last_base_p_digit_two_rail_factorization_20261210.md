# The last base-p digit switches the two edge rails

The [prime-between-half-degree split](slack_seminar_rectangle_edge_signed_groups_through_29_20261210.md) is one instance of an exact reduction at every odd prime on **both** rails. Write $T_{N,0}(v)$ for the monic unsigned polynomial of order $2N+1$, and $T_{N,1}(v)$ for order $2N+2$ after removing the permanent zero, both in the variable $v=u^2$ of the centered generating function. For an odd prime $p$, put
\[
 L=(2N+\delta)\bmod p,\quad r=\lfloor L/2\rfloor,\quad
 \epsilon=L\bmod2,\quad K=N-r .
\]
Then in $\mathbb F_p[v]$,
\[
 \boxed{\displaystyle T_{N,\delta}(v)=
 \left[\prod_{j=0}^{K-1}\bigl(v-(j+\delta/2)^2\bigr)\right]T_{r,\epsilon}(v).}
\]
(The equality is reduction modulo $p$; all coefficients are in $\mathbb Z[1/2]$.) Thus only the last base-$p$ digit determines the smaller residual edge polynomial, and its parity decides which rail it comes from.

## Factorial proof

The common monic expansion from the [central factorial ladder](slack_seminar_centered_edge_generating_function_square_interlacing_20261210.md) is
\[
 T_{N,\delta}(v)=\sum_{k=0}^N(-1)^{N-k}
 \frac{(2N+\delta)!}{(2k+\delta)!}\,4^{k-N}
 \prod_{j=0}^{k-1}\bigl(v-(j+\delta/2)^2\bigr).
\]
For $k<K$ the factorial ratio contains a factor $p$, so only the last $r+1$ terms survive. Their common product is precisely the product through $K-1$. Write $k=K+a$ and $2N+\delta=Bp+L$. The remaining factorial ratio reduces to $L!/(2a+\epsilon)!$, and the remaining centers begin at $K+\delta/2=(Bp+\epsilon)/2\equiv\epsilon/2\bmod p$. Since also $N-k=r-a$, the remaining sum is exactly $T_{r,\epsilon}$.

Each complete run of $p$ centers in the prefix contributes
\[
 \prod_{j\in\mathbb F_p}(v-j^2)=v(v^{(p-1)/2}-1)^2 .
\]
In particular if $p\le N$ the prefix has at least one full run, so the unsigned discriminant is automatically divisible by $p$. When $N<p<2N$ on the odd rail, the prefix instead consists of zero and every nonzero square once, recovering the split-place argument with a lower-rung residual from the even rail.

As a small example, the order-27 odd rung has $N=13$. At $p=3$ its reduction is
\[
 T_{13,0}(v)\equiv v^4(v-1)^8(v+1).
\]
Here $L=2$ contributes the residual degree-one odd rung; the preceding four complete three-cycles supply the other twelve degrees. The leading shift and norm bias depend on the rail, but the residue splice itself is a single formula.
