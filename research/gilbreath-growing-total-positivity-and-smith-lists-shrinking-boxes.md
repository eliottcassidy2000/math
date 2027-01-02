# Growing totally positive triangles of actual prime gaps

Fix distinct primes $p,q$ and $0<\epsilon<1$. Write $L=\log X$, $J=\log L$. For **every sufficiently large** $X$ and **each** integer $1\le M\le\exp(J^{\epsilon/2})$, there are at least
\[
                 {X\over L}\exp(-J^\epsilon)
\]
pairwise disjoint runs in $[X,2X]$ of $m+1$ consecutive primes, with $m=\lfloor c\log\log J\rfloor$ for a sufficiently small absolute $c>0$, satisfying all of the following.

1. For the half-gaps $g_i$ and iterated adjacent absolute differences $G_{t,i}$, every cell is divisible by $M$. Every entry is $\ge L\exp(-J^\epsilon)$ and the span is at most $L$.
2. Every fully present minor of this triangular array is positive and at least half its main diagonal product.
3. All local minor formulas and both Smith lists in the [fixed-size result](https://github.com/eliottcassidy2000/math/blob/72a255fa699b50e3a36a39cab0f5ef838fc39ef4/research/gilbreath-positive-density-all-minors-and-opposite-smith-lists.md) hold. In particular for the top-left $h\times w$ rectangle the $p,q$ valuations of the gcd of the size-$r$ minors are $r v_p(g_{r-1})$ and $r v_q(g_{h+w-r-1})$, respectively.

Here $\log\log J$ is the **fourth** iterated natural logarithm of $X$. This is not a positive-density claim at growing size, nor a theorem about the anchored left edge.

## Paying for all the boxes

Use the [proof of Maynard's Theorem 3.3, equations (6.20)–(6.26)](https://arxiv.org/pdf/1405.2593#page=10), with his progression modulus 2, residue 1 and $x=\lceil X/2\rceil$. Put $H=\log x$. Request $m+1$ primes, so that his $k=\lceil\exp((m+1)/c_1)\rceil$ is $O((\log J)^{1/2})$ on taking $c<c_1/2$. This is within the uniform range in that proof. Take the ambient $\eta\asymp k^{-4}(\log k)^{-2}$ with sufficiently small constant, unchanged from the sieve. For any subfamily of $N$ admissible offset tuples in its range the same estimates give at least
\[
                 x\,H^{-k}\exp(-O(k^5))N                       \tag{1}
\]
successful base positions, up to an absolute constant. Indeed, (6.22) gives at least $x H^k \exp(-O(k^2))$ per admissible tuple in the weighted sum. The positive contribution per base is at most $k H^{2k}\exp(O(k/\rho))$ with $\rho\asymp k^{-3}/\log k$. Uniqueness of the rough tuple in (6.20) prevents multiplicity at a given base and excludes intervening primes. The restriction is on the family summed over, **not** on the set of other shifts screened in (6.20). We do not need uniform prime distribution inside any of the tiny offset boxes.

Use candidate forms $2n+1+2b_j$, $0\le j<k$. Let $R=2^{5k^2}$, $e_j=2^j-1$ and choose $b_j$ within relative error $1/4$ of
\[
                      T R^{e_j},\qquad T={\eta H\over 8R^{e_{k-1}}}.
\]
These are disjoint increasing boxes within the allowed range. For the two local coordinates take $D_0=k^3+2$ and prescribe
\[
 v_p(b_j)=v_p(M)+D_0\,2^j,\qquad
 v_q(b_j)=v_q(M)+D_0\,2^{k-1-j}.
\]
Also require divisibility by $M$ and every prime up to $k$. The conditions contain one residue per coordinate modulo a common $W$ with
\[
 \log W\le \log M+O_{p,q}(k\log k+k^3 2^k).
\]
Take the product of $M$, the primorial and $(pq)^{D_0 2^k+1}$, using the Chinese remainder theorem to impose exact valuations. This is a modulus for **selecting offsets only**, not for restricting the sieve variable $n$. Small primes see just $2n+1$ and larger primes cannot cover all residues, so every tuple is admissible.

Now $\log(H/T)=O(k^2 2^k+\log k)$, so $T/W\to\infty$. Each box gives at least $T/(4W)$ choices. Thus
\[
 \log(H^k/N)\le k\log(4HW/T)
 \ll_{p,q} k\log M+k^4 2^k=o(J^\epsilon).
\]
Also $k^5=o(J^\epsilon)$. Formula (1) supplies $x\exp(-o(J^\epsilon))$ bases. Discard $O(H)$ endpoint bases, choose the first $m+1$ primes, divide by $O(H)$ for repeated starts of a run and by $O(m)$ for overlaps in prime index. This proves the count, with room in the exponent.

## Uniform signs and the local costs

Fix any surviving indices $j_0<\cdots<j_m$. Every subsequence of $2^j-1$ is strictly convex, because at a triple $a<b<c$ the last jump is at least $2^b$ and the preceding one is smaller. A cell of the ordinary difference triangle is $\Delta^{t+1} b_{j_i}$ in subsequence notation. After scaling by $T$, the last monomial has exponent $e_{j_{i+t+1}}$ and coefficient in $[3/4,5/4]$, while the absolute coefficient sum is at most $(5/4)2^m$. Thus every cell is positive, at least $T/2$, and ordinary and absolute differences agree.

In any size-$r$ minor the unique leading assignment is the main diagonal by strict convexity. Its coefficient is at least $(3/4)^r$ and the combined coefficient norm is at most $r!(5/4)^r2^{mr}$. All remaining exponents drop by at least one. Since $r,m\le k$, the norm divided by $R$ is less than one quarter the leading coefficient for large $k$. Thus the determinant is at least three quarters the leading term while the product of the diagonal entries is at most five quarters that term. The stated lower bounds follow. This uses a deliberately coarse sign threshold.

The induced valuations of the half-gaps at $p$ are strictly increasing convex and at $q$ strictly decreasing convex, with increments in absolute value at least $D_0$. In the [local argument, §3](https://github.com/eliottcassidy2000/math/blob/72a255fa699b50e3a36a39cab0f5ef838fc39ef4/research/gilbreath-positive-density-all-minors-and-opposite-smith-lists.md#3-local-orders-and-cancellation), the only extra requirement is that the binomial Vandermonde valuation be below $D_0$. Its numerator is bounded by $k^{k(k-1)/2}$, so this holds. No uniformity in the primes $p,q$ or a simultaneous common run for different moduli is assumed.
