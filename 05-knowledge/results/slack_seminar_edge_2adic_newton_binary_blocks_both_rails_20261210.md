# Binary digits give the exact 2-adic factors of both edge rails

The [central-factorial generating function](slack_seminar_centered_edge_generating_function_square_interlacing_20261210.md) gives a complete local factorization-degree dictionary at 2. The degree-$N$ unsigned polynomial on either rail has one irreducible factor over $\mathbb Q_2$ of degree $2^a$ for each 1-bit $2^a$ of $N$, and no others. On the signed rail, each corresponding factor remains irreducible with degree $2^{a+1}$ (after removing the permanent zero on the even rung). In particular every unsigned degree that is a power of two gives irreducibility over $\mathbb Q$, and any rational factor degree in general is a sum of a subset of the binary blocks.

## Odd rung: central factorials at the squares

For order $2N+1$, make the unsigned polynomial monic. From the central-factorial expansion, the scalar multiplying $\prod_{j=0}^{k-1}(v-j^2)$ has valuation
\[
 v_2\left(\frac{(2N)!}{(2k)!}4^{k-N}\right)
 =s_2(k)-s_2(N),
\]
where $s_2$ denotes the binary digit sum. Signs do not affect valuations. Write the binary expansion $N=2^{a_1}+\cdots+2^{a_t}$ with $a_1>\cdots>a_t$, and let $b_j$ be the partial sums, including $b_0=0$. The lower convex hull of the points $(k,s_2(k))$ has exactly the vertices $(b_j,j)$. Indeed between successive partial sums a nonzero remainder contributes at least one new bit, so all intervening points lie strictly above the segment.

This is also the coefficient Newton polygon, shifted down by $s_2(N)$. Every central factorial has integral lower coefficients; contributions from larger $k$ lie at or above their own point on a *strictly rising* convex hull, hence strictly higher than the hull at the degree under consideration. So at each hull vertex the leading term of its own central factorial has its predicted valuation, without possible cancellation. The slopes are $1/2^{a_j}$ with widths $2^{a_j}$.

By the [Newton polygon root theorem](https://kskedlaya.org/18.787/newton-poly.pdf), the roots in one segment have valuation $-1/2^{a_j}$. Any irreducible factor containing such a root has degree at least the denominator, since the value-group index divides its local field degree. Its conjugates have the same valuation, and exactly $2^{a_j}$ roots are available. Hence it consumes exactly that entire block. For the signed roots $u$ with $u^2=v$, valuations are halved, doubling both the denominator and the available root count. The same argument gives one irreducible block of twice the degree.

## Even rung: central factorials at triangular numbers

For order $2N+2$, use the coordinate $h=2u$, remove the permanent factor $h$, and write the unsigned variable as $w=h^2$. The monic polynomial is the alternating sum of the odd numerator coefficients multiplied by $(2N+1)!$. Its term at index $k$ is, up to sign,
\[
 \frac{(2N+1)!}{(2k+1)!}\prod_{j=0}^{k-1}(w-(2j+1)^2).
\]
Set $w=1+8z$ and divide by $8^N$ to make it monic in $z$. The factors then use the integers $j(j+1)/2$ rather than the squares. Now the scalar valuations are
\[
 k-N+s_2(k)-s_2(N).
\]
Adding the linear term $k-N$ to the same binary hull increases every slope by one, and does not alter its breakpoints. The same coefficient argument applies, giving $v_2(z)=-1-1/2^{a_j}$ and one unsigned factor of degree $2^{a_j}$ per binary block. Equivalently
\[
 v_2(w-1)=2-1/2^{a_j}.
\]
For a signed root $h$, $(h-1)(h+1)=w-1$ has valuation below two. Since $(h+1)-(h-1)=2$ has valuation one, the two valuations must be equal and less than one. Thus $v_2(h-1)=1-1/2^{a_j+1}$, again doubling the denominator and forcing one irreducible signed block of degree $2^{a_j+1}$.

The two rails have different real anchors and different 2-adic translations, but the same binary-block factor degrees. The result is local at 2; it does not by itself imply that all global Galois groups are full when $N$ has multiple nonzero bits.
