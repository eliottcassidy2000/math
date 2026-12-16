# A Zeckendorf sign matrix that separates collision growth from center growth

**PROVED.** For the actual Rule 30 seed, the matrix of parity reads on nonadjacent masks has nearly maximal effective rank for the pair of center and visible neighbor, and for the three collision bits. This holds on **any** list of distinct starts, even at arbitrarily sparse scales, with a quantitative length cost. For the center alone, the same matrix in an iterated limit gives an exact criterion for nonperiodicity. The transfer has an exact multiplicative correction which can be removed by a quotient at two out of every three lengths.

These statements concern a matrix of parity reads. The [ordinary signed time cut](../../../research/rule30-rank-staircase.md) has one cell per entry, and its divergence would also imply balance. The distinction matters. Even the indicator of powers of two passes the nonperiodicity test below and has density zero.

## The read and its two ranks

Take a binary vector word $X_t$ with $d$ coordinates. Select $m$ distinct nonnegative starting dates $u_1,\ldots,u_m$ and a common length $n$. Write $X[i]$ for the block starting at $u_i$. For each coordinate independently take a length-$n$ Zeckendorf mask, uniformly over all $F_{n+2}$ legal choices. The sign matrix is
$$
 A_{i,z}=(-1)^{\sum_{b=1}^d z_b\cdot X_b[i]},\qquad
 G_{ij}=F_{n+2}^{-d}(AA^\top)_{ij}
        =\prod_{b=1}^d \rho(X_b[i]\oplus X_b[j]).
$$
Here $\rho$ is the normalized [signed Fibonacci sum](RULE30-NIM-MASKS.md). The mask alphabet is a product across coordinates. Its adjacent-position restriction is within each coordinate. Define
$$
         P_X=m^{-2}\sum_{i,j} G_{ij}^2,\qquad D_X=1/P_X .
$$
Thus $P_X$ is the mean of four sign reads, using two independent starts and masks with replacement. $D_X$ is the effective rank and never exceeds $m$. If $r_X$ is the binary rank of the original flattened blocks, there are at most $2^{r_X}$ different sign rows. Cauchy on squared singular values gives $D_X\le\operatorname{rank}_{\mathbb R} A\le 2^{r_X}$.

Write $H_{ij}$ for the Hamming distance of the flattened blocks. The two-sided estimate gives
$$
 |G_{ij}|\le2^d\varphi^{-H_{ij}},\qquad
 |G_{ij}|\ge 2^{-d}\varphi^{-3H_{ij}}\quad(n\ge3H_{ij}).
$$
For fixed $d$, along any choice of growing lengths $n$, $P_X\to0$ iff $H_{ij}\to\infty$ in probability for independent uniform starts in the list. This permits extremely uneven gaps.

## Unconditional physical rank

For the single seed write $c_t=a_t(0)$, $m_t=(1-c_t)a_t(1)$ and $N_t(x)=a_t(x)a_t(x+1)$. Use
$$
 W=(c,m),\qquad D=(N(-1),N(0),N(-2)\oplus N(1)).
$$
The letter $D$ without a subscript denotes this three-bit word. Set $U=\max_i u_i$ and
$$
     n_W(h)=(U+1)(2^h-1),\qquad
     n_D(h)=(142U+33)(16^h-1)/15.
$$
For $X=W$ or $D$, every $n\ge n_X(h)$ forces $H_{ij}\ge h$ whenever $i\ne j$. Consequently
$$
       \frac1m\le P_X\le\frac1m+4^d\varphi^{-2h}.                       \tag{1}
$$
In particular $h=\lceil\log_\varphi m\rceil$ gives $D_X=m-O(1)$ and $r_X\ge\log_2 m-o(1)$. The complete mask matrix need never be constructed.

**Proof.** Compare dates $u<v$ on a block beginning at relative date $t$. By the [inverse decoder](RULE30-NIM-SEAMS.md#proof-of-gluing), agreement for $W$ lasts at most $v+t$ dates. Thus taking the next endpoint $t'=2t+U+1$ forces a difference on $[t,t')$. For $D$, agreement of length $l$ gives a prefix of length $v+t+l$ with period $v-u$ from $u+t$. The [marked-strip theorem](RULE30-NIM-18.md#three-collision-bits-force-aperiodicity) gives
$$
 v+t+l\le16\max(u+t,2)+140(v-u).
$$
In particular $l\le 15t+139U+32$. Taking $t'=16t+142U+33$ suffices. Iterate $h$ times from zero to get disjoint intervals of forced disagreement. The estimate of $G$ now proves (1).

## The center alone, and how much the other bit can hide

Fix **any** infinite list of distinct starts and use its first $m$ members. For every binary word $X$,
$$
 \lim_{m\to\infty}\lim_{n\to\infty} P_X=0
     \quad\Longleftrightarrow\quad X\text{ is not eventually periodic},       \tag{2}
$$
where the left side requires existence of the displayed limits. Indeed for a nonperiodic word every two translates disagree infinitely often or their lag would be a tail period. Thus the inner limit is $1/m$. Conversely if $X$ has onset $T$ and period $p$, then $P_X\ge1/(T+p)$ since equal translates give identical rows. This proves the equivalence even with both limits replaced by lower limits. No quantitative length as in (1) is asserted for the center.

A more targeted comparison uses two starts. Write $G^X_{12}$ for their inner product. Use $W=(c,m)$, with $m$ in a superscript now denoting the visible bit. Then
$$
            G^W_{12}=G^c_{12}G^m_{12}.
$$
For every $n\not\equiv1\bmod3$ the denominator $G^m_{12}$ is nonzero. Indeed each signed numerator has the parity of $F_{n+2}$. Therefore the ratio recovers **exactly** the missing center correlation. If a fixed pair of translated centers differs only finitely often, the absolute ratio is bounded below as $n\to\infty$ by the lower mask estimate. To get nonperiodicity one must use sufficiently many different lags, since finitely many mismatches for even one lag would prove periodicity, whereas infinitely many mismatches for that lag need not exclude another period.

For example take $u_j=F_{j!+1}$ and $v_j=F_{j!+2}$ for $j\ge2$. Their gap $F_{j!}$ is eventually divisible by each prescribed period. The Fibonacci pair advances invertibly modulo that period, so the initial state $(0,1)$ returns and the return length divides all sufficiently late factorials. If the center is eventually periodic, then **for every sufficiently large $j$ and every allowed $n$ the ratio is exactly one**. If it is nonperiodic, the ratio tends to zero in length at each fixed $j$. Hence even a subsequence of pairs with a single length at which the ratio differs from one suffices for nonperiodicity. For the latter implication $j$ must grow. The same holds on any unbounded subsequence of the indices.

In particular (1) shows exactly what a periodic center would cost on those starts. At all large $j$ the visible word itself would have to meet every disjoint disagreement interval in the proof for $W$. With $h$ such intervals its absolute correlation would be at most $2\varphi^{-h}$. A single late violation would disprove that candidate period. The absolute smallness of the paired correlation alone cannot decide the ratio. A constant first coordinate and any nonperiodic second coordinate already show the logical gap for arbitrary words. The [eastern observer](RULE30-NIM-RESET-FIBONACCI.md) uses the actual rule to constrain this freedom.

Finally $N_t(-1)=c_t(1-c_{t+1})$ is itself a legal Zeckendorf pattern. When $c_t=1$ the next center bit is $1\oplus a_t(-1)$. A fall cannot recur on the next tick. Thus divergence for this one product would also suffice. It is not necessary as an abstract word test. Concatenate $001$ and $011$ following any nonperiodic binary sequence. Both fall at the same block boundary, and the middle bits retain the nonperiodic sequence.

## Finite-exact check

Use all 153 unordered pairs of starts $F_2,\ldots,F_{19}$ at length 257 on the actual single seed. The last column bounds the mean $G_{ij}^2$ over **different** starts. Each bound was checked by integer arithmetic.

| Observation | Minimum distance | Maximum distance | Off-diagonal mean at most |
|---|---:|---:|---:|
| Center | 106 | 153 | $10^{-68}$ |
| Visible bit | 72 | 115 | $10^{-52}$ |
| Center falls | 77 | 121 | $10^{-55}$ |
| Pair $W$ | 193 | 266 | $10^{-121}$ |
| Collision vector $D$ | 272 | 379 | $10^{-185}$ |

The sign test aggregates the full mask set at length 257. It makes no claim about shorter probes or limiting balance. The [checker](rule30_ferrers_masks.py) also enumerates all 524,287 binary disagreement words of lengths zero through 18, using direct summation through 10 as a control.

~~~sh
python3 -B rule30_ferrers_masks.py
python3 -O -B rule30_ferrers_masks.py
~~~
