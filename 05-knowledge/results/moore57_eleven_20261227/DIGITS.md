# The 88 reflection, the three floor sums and the first failure at 121

**PROVED** for the arithmetic models below. Graph statements are **CONDITIONAL** on their stated hypotheses. The reflection and the comparison of a floor sum with the spectral discriminant are choices of maps. A graph need not supply either one.

## Which coordinate gives 88?

Use the [changing Fibonacci coordinate](../catalan_moore_fibonacci_20261227/DIGITS.md) and the [signed Moore diagonals](../moore55_level11_signed_fibonacci_diagonals_20261201/README.md). Let $U_n,G_n$ both follow $X_{n+2}=X_{n+1}+uX_n$, starting respectively at $(0,1)$ and $(1,2)$. Multiplying the series by the recurrence polynomial gives, for $u>0$ and $b>(1+\sqrt{1+4u})/2$,
$$
 \sum_{n\ge0}U_n b^{-n-1}=\frac{1}{b^2-b-u},\qquad
 \sum_{n\ge0}G_n b^{-n-1}=\frac{b+1}{b^2-b-u}.
$$
These are coefficients before carrying. This distinction matters in the [decimal complement calculation](../decimal_998001_complement_lift_and_digit_cubes_20261209.md) and the [89 and 11 calculation](../absolute_golden_11_89_square_frame_trace_jets_20261209.md).

At weight $u=d-1$ and base ten we get

| $d$ | $u$ | raw denominator $91-d$ | value for $G$ |
|---:|---:|---:|---:|
| 2 | 1 | 89 | $11/89$ |
| 3 | 2 | 88 | $1/8$ |
| 7 | 6 | 84 | $11/84$ |
| 57 | 56 | 34 | $11/34$ |

Thus $89-34=F_{11}-F_9=F_{10}=55$. Exactly the cubic case cancels the factor 11 here. In general the cancelled factor is $\gcd(b+1,d-3)$ by substituting $b=-1$ in the denominator. At $d=3$, $G_n(2)=2^n$ explains the cancellation directly.

For a diameter-two Moore graph of degree $d$, let $H$ be its adjacency matrix, $L=I+H$ and $W$ the sum-zero subspace. Counting common neighbors gives $H^2+H=(d-1)I+J$. Consequently on $W$,
$$
 L^2=L+(d-1)I,\qquad (10I-L)^{-1}=\frac{10I+H}{91-d}\quad(d\ne91).
$$
This identifies the decimal denominator in the graph equation. The [spectral multiplicity condition](../moore_3_5_15_interpolation_hinge_spc_20261208.md) supplies a second test. Write $t=\sqrt{4d-3}$. If $d>2$, the multiplicities $f,g$ of $(-1\pm t)/2$ satisfy $f+g=d^2$ and $t(f-g)=d(d-2)$ by trace. Hence $t$ is integral and $t\mid15$, since $16d(d-2)=(t^2+3)(t^2-5)$.

## The three counts at the fixed pentagon

In the notation of [the two quotient symmetries](../../../research/chan-pak-two-intact-readings.md#two-quotient-symmetries-and-the-three-sequences), sum over $1\le i,j<p$ for an odd prime $p$. Put
$$
 q_{ij}=\lfloor ij/p\rfloor,\qquad
 \delta_{ij}=\lfloor(i-j+p-1)/p\rfloor=\mathbf1_{i>j}.
$$
Then
$$
 \begin{aligned}
 C&=\sum q_{ij}=(p-2)(p-1)^2/4,\\
 A&=\sum(q_{ij}+\delta_{ij})=(p-2)(p-1)(p+1)/4,\\
 B&=\sum(3q_{ij}-\delta_{ij})=(p-2)(p-1)(3p-5)/4 .
 \end{aligned}
$$
For fixed $i$, the residues of $ij$ permute $1,\ldots,p-1$, so the row sum is $(i-1)(p-1)/2$. The correction in each direction is $T_{p-2}=\binom{p-1}{2}$, where $T_j=j(j+1)/2$. For composite modulus $m$ the first formula gains $\tfrac12\sum_{i=1}^{m-1}(\gcd(i,m)-1)$ over the polynomial value, because each multiple of $\gcd(i,m)$ occurs that many times when $j$ includes zero.

**Uniqueness.** If $C(p)=4d-3$ for a Moore degree $d>2$, then $p-2=s^2$ and $t=s(s^2+1)/2$ for odd $s>0$. At $s=1,3,5$ this gives $1,15,65$ and the expression increases. Only $s=3$ passes $t>1$ and $t\mid15$. Thus $p=11$, $d=57$.

There is an independent argument using the [conditional fixed pentagon](../moore_fixed_order_spectra_20261124/ORDER11-ORBIT-PACKETS.md). Suppose an automorphism of order $p$ fixes exactly a pentagon. At each fixed vertex the remaining $d-2$ neighbors fall into free orbits, so $p\mid d-2$. The same proposed equality gives
$$
 -1/2\equiv C(p)=4d-3\equiv5\pmod p.
$$
Again $p=11$. Furthermore no two fixed vertices share an outside neighbor by girth five. The number of free orbits beyond the pentagon and its neighbors is therefore
$$
 \frac{d^2+1-5-5(d-2)}p=\frac{(d-2)(d-3)}p=270=A(11).
$$
The triple $(C,A,B)=(225,270,630)$ has $A-C=3C-B=45=T_9$. This matches the discriminant and the number of remote columns. Equality of dimensions alone gives no preferred labeling of those columns by frames.

## The reflected windows have exactly one pair

Take $h=22\cdot3^k$, $k\ge0$, and reflect the interval $[h+1,3h-1]$ in its midpoint. Write $x=2h+r$, $y=2h-r$. For positive integers $x,y$ so related, membership in the interval, the strict triangle inequalities for $(x,y,2h)$, and $xy>3h^2$ are equivalent. Indeed
$$
 T_x+T_y-2T_{2h}=r^2
 =\left(\frac{x+y}{2}\right)^2-xy,
$$
and each test says $|r|<h$. Equality at the excluded endpoints gives a degenerate triangle. This recasts the [arithmetic and geometric means](../means_golden_crt_mersenne_spoke_20261206/README.md) as a triangular-number test.

Call $d$ a formal degree when $4d-3$ is a square. If both entries are formal then
$$
 a^2+b^2=4(x+y)-6=352\cdot3^k-6.
$$
For $k=1$ the right side is $1050\equiv6\bmod9$, and for $k\ge2$ it is $3\bmod9$. Squares summing to zero modulo 3 must both vanish modulo 3, forcing divisibility by 9. At $k=0$ the only representation of 346 by positive squares is $11^2+15^2$ (test the smaller odd root from 1 through 13). Thus the only unordered pair in all windows is **31 and 57**, with $|r|=13$. The gap 11 of degree 31 fails the trace condition.

For odd $d$, the affine coordinate $z=(d-1)/2$ makes formality equivalent to $z=T_j$ since $8T_j+1=(2j+1)^2$. The pair becomes $(15,28)=(T_5,T_7)$. Tripling $d$ sends $z$ to $3z+1$. The obstruction modulo 9 covers every reflected pair in the next window, including the tripled pair. The [twin sandwich](../dyadic_twin_gate_catalan_moore_20261205/README.md) has a separate boundary here. Two formal degrees differing by two require $(b-a)(b+a)=8$ with positive odd roots $a<b$, giving just degrees 1 and 3. The pair at 88 instead comes from spectral roots $13\pm2$. In general roots $q\pm2$ for odd $q\ge3$ give degrees $(q^2+7)/4\pm q$.

## Simultaneous zeros modulo 11 fail at the next power

The reflected weights are $30$ and $56$. For $N\ge0$,
$$
 G_N(30)\equiv(1+3N)6^N\pmod{11},\qquad
 G_N(56)=\frac{3\cdot8^N+2(-7)^N}{5}.
$$
The first identity follows by recurrence at the double root 6, the second by the two distinct roots. The first vanishes precisely at $N\equiv7\bmod11$. The second vanishes modulo 11 exactly when $2^N\equiv3\bmod11$, because $8/(-7)\equiv2$. The order of 2 is 10 and $2^8\equiv3$. Hence the joint zero set is **exactly** $N=18+110j$ for integers $j\ge0$.

For the lift, $8^{10}\equiv45=1+44$ and $(-7)^{10}\equiv23=1+22$ modulo 121. Their eleventh powers are both 1 modulo 121. In fact $G_8(56)\equiv0\bmod121$ and binomial expansion gives
$$
 G_{8+10m}(56)\equiv G_8(56)+m\frac{44\cdot3\cdot8^8+22\cdot2(-7)^8}{5}
 \equiv66m\pmod{121}.
$$
Every joint zero has $m=1+11j$, so $G_N(56)$ is exactly divisible by 11 there. **No simultaneous zero lifts to 121**, even allowing a different index.

For a degree-57 graph and $N\ge1$, the recurrence on the integral sum-zero lattice gives
$$
 L^{N+1}+L^N=G_N(56)L+56G_{N-1}(56)I.
$$
At the joint zeros this operator equals $I$ modulo 11 (evaluate the scalar at the root 8, where $9\cdot8^{18}\equiv1$). It cannot be scalar modulo 121. For a vertex $w$, choose a neighbor $u$ and a distinct nonneighbor $v$ of $w$. The $w$ coordinate on $e_u-e_v$ is 66 modulo 121, whereas every scalar gives zero. This rules out a simultaneous scalar lift along this specific reflection. The Moore equations themselves impose no such lift, so the existence problem remains open along this route.
