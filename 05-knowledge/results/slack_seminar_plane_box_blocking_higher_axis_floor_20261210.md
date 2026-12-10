# An integer Walsh floor for the higher-axis trusted budget

Let $B_k$ be the smallest set meeting every box of affine two-planes in $(\mathbb F_2^3)^k$. Euler's exact three-axis result gives $B_3=22$. It propagates to a lower bound stronger than simply doubling on every additional axis:
\[
 B_k\ge 3\cdot2^k-2\qquad(k\ge3).
\]
In particular the four-axis budget is at least 46, not 44, and at most 64 (take the product of two eight-site two-axis blockers).

**General one-axis test.** Suppose a blocker has $N$ sites and that $b$ is a lower bound for $B_{k-1}$. Its marginal counts $w_x$ on any fixed axis must give at least $b$ on every plane, since the sites above that plane project to a blocker in the remaining axes. For each nonzero frequency $a$ this means that both complementary sums $(N\pm\widehat w(a))/2$ are at least $b$, or $|\widehat w(a)|\le N-2b$. Parseval gives
\[
7(N-2b)^2\ge 8\sum_x w_x^2-N^2\ge s(8-s),\qquad s=N\bmod8.
\]
The second inequality is attained by the most even integer distribution, with $s$ entries one higher than the other $8-s$.

Start with $b=22$. The two candidate budgets $N=2b$ or $2b+1$ have $s=4$ or 5, so their right-hand sides are 16 or 15, respectively, whereas the left-hand sides are 0 or 7. Hence $B_4\ge46$. The same two residues recur if $b=3\cdot2^{k-1}-2$, yielding $B_k\ge2b+2$ and the stated induction. This does not assume any symmetry, distinct fibers, or a field-line construction.

There is also a projected version. For any chosen block of $j$ axes let $n(u)$ count sites above $u\in(\mathbb F_2^3)^j$ and use a lower bound $b\le B_{k-j}$. Every choice of $j$ cuts has all $2^j$ quadrant counts at least $b$. Hence every nonconstant Walsh coefficient on the $j$ axes is bounded by $N-2^jb$: take the prescribed nonzero coordinate frequencies and use arbitrary nonzero cuts in the zero-frequency coordinates, then sum with signs over the quadrants. With $Q=8^j$ and $s=N\bmod Q$, Parseval gives
\[
 (Q-1)(N-2^j b)^2\ge s(Q-s).
\]
Full quadrant restrictions are stronger than these scalar bounds; the exact 21-site obstruction already exploited integrality of their joint table.

Product blockers give $B_{j+\ell}\le B_j B_\ell$. For large $k$ a separate probabilistic upper bound is $B_k\le\lceil 2^k(k\ln14+1)\rceil$: sample uniform sites, as each box contains a fraction $2^{-k}$ of the space and there are $14^k$ boxes. Determining whether $B_k/2^k$ stays bounded is not settled by these comparisons.
