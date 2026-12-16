# Unbounded rank at the center of the nonlinear recurrence

**PROVED for the single seed.** The matrix of **black-black collision currents evaluated at the center** has at least half the possible rank on long consecutive strips of durations. Even exponentially separated durations work if each retains its successor and a common large dyadic offset. Every sampled start can be strictly smaller than its duration.

The choice of durations matters. A non-dyadic current can include a large contribution canceled by the free linear evolution. The center bit itself is the sum of those two terms. Below, a single carry correction isolates the exact rank needed for [Problem 1](https://rule30prize.org/). That corrected growth is **OPEN**. In particular this does not prove growth of the original matrix with just one column per power of two.

## Displacement by one tick

Let $a_t$ be the row at age $t$, $a_0(x)=[x=0]$, and $c_t=a_t(0)$. Work over the binary field. The same Rule 30 step has two expansions
$$
 a_{t+1}=Qa_t+N_t=Pa_t+M_t,\quad
 (Qf)(x)=f(x-1)+f(x)+f(x+1),\quad (Pf)(x)=f(x-1)+f(x),
$$
$$
 N_t(x)=a_t(x)a_t(x+1),\qquad M_t(x)=(1-a_t(x))a_t(x+1).
$$
Use **duration** $l$ as subscript in this note. Define only the center entries
$$
 C_l(t)=\sum_{i=0}^{l-1}(Q^{l-1-i}N_{t+i})(0)=c_{t+l}+(Q^l a_t)(0)
$$
and $U_l(t)$ by replacing $Q,N$ with $P,M$. These are the [three-term block current](../../../01-canon/theorems/THM-4210-rule30-lossless-dyadic-block-current-cartier-tree.md) and the [sheared Pascal current](../../../research/rule30-rank-wedge.md). The elementary displacement equations are
$$
 \begin{aligned}
 C_{l+1}(t)+C_l(t+1)&=(Q^l N_t)(0),\\
 U_{l+1}(t)+U_l(t+1)&=(P^l M_t)(0).                                  \tag{1}
 \end{aligned}
$$
The final center bit cancels. What survives is a transport of just the **first** nonlinear row.

Take $n\ge1$ and a power of two $H>2n+1$. In both arrays take the $n+2$ durations $H,\ldots,H+n+1$ as columns. For $C$ take the $n+1$ starting dates $1,\ldots,n+1$ as rows, and for $U$ take $0,\ldots,n$. Then
$$
                  \operatorname{rank} C,\ \operatorname{rank} U
                      \ \ge\ \lceil n/2\rceil.                       \tag{2}
$$

Indeed evaluate (1) at $l=H+s$, $0\le s\le n$, on the first $n$ rows. Both $Q^H$ and $P^H$ are the same stencils dilated by $H$. Their noncentral terms miss the support of $Q^sN_t$ and $P^sM_t$ at these dates. Thus the displacement arrays are $(Q^s N_t)(0)$ and $(P^s M_t)(0)$.

For $C$, write a row by its radial bits $N_t(0)$ and $N_t(-j)+N_t(j)$ for $1\le j\le n$. This is the [radial fold of THM-3468](../../../01-canon/theorems/THM-3468-rule30-radial-green-fold-innovation-discrepancy-and-fixed-seed-carrier-boundaries.md). Reading $Q^s$ for $s=0,\ldots,n$ is an invertible triangular operation on these bits. At radius $s$ the coefficient is one, from the unique outer path, and larger radii cannot occur. At each $1\le t\le n$ the **last** live radial bit is at $j=t$. The two westernmost sites are black from age one onward by the update, while $a_t(t+1)=0$. Hence $N_t(-t)=1,N_t(t)=0$.

For $U$ the same triangular operation is the Pascal matrix on $M_t(-j)$. The last one is at $j=t+1$, since a white site lies immediately west of the leftmost black site. Both displacement arrays therefore have rank $n$. Each is the sum of two submatrices of its current array, proving (2).

### Sparse durations

The displacement array for $C$ has $n+1$ columns and rank $n$. Retaining any $b$ of its columns leaves rank at least $b-1$. Hence using just the corresponding $b$ duration pairs $H+s,H+s+1$ in $C$ forces rank at least $\lceil(b-1)/2\rceil$. This holds for any $s$ list in $[0,n]$, including powers of two, Fibonacci numbers or indices separated by arbitrary gaps. The ordered time rows are still used.

There is a more economical square at dyadic offsets $s_1<\cdots<s_b\le n$. Evaluate (1) at $l=H+s_j$, $t=s_i$, and include also the reference column $l=H$. Subtract that reference to obtain exactly
$$
                    N_{s_i}(-s_j)+N_{s_i}(s_j).
$$
This is **unit lower triangular**. Thus rank at least $\lceil b/2\rceil$ already follows on the sampled current rows $s_i,s_i+1$ and duration pairs including the reference. This is a sparse all-width rank theorem on the actual black-black product. It is the support edge of the first product row that supplies the pivots.

## How to isolate the rank which would settle the prize

Fix a power of two $H\ge n$. Use $0\le t<n$ and **all** $l\ge H$ as durations. Let $\Delta_H c(z)=c_{z+H}+c_z$. For the sheared current,
$$
       U_{l+H}(t)+U_l(t)=\Delta_H c(l+t).                            \tag{3}
$$
Indeed $(P^{l+H}+P^l)a_t$ at the center reads $P^l a_t$ at $-H$, which vanishes since $t<H$ and the propagation is one-sided. This works at every $l$, even across a carry.

For $C$ write $l=kH+s$, $0\le s<H$. Let $\epsilon_k$ be the coefficient at offset one in $Q^k$. Then
$$
 \begin{aligned}
 \Delta_H c(l+t)
    &=C_{l+H}(t)+C_l(t)+(\epsilon_k+\epsilon_{k+1})E_s(t),\\
 E_s(t)&=(Q^s a_t)(-H)+(Q^s a_t)(H).                               \tag{4}
 \end{aligned}
$$
Indeed $Q^{kH}$ reads multiples of $H$. The support of $Q^s a_t$ lies strictly within radius $2H$. Offset zero has coefficient one in every $Q^k$ by symmetry and the update. The two coefficients at distance one are equal. Equivalently $\epsilon_k=v_2(k+1)\bmod2$, since $\epsilon_{2m}=0$ and $\epsilon_{2m+1}=1+\epsilon_m$ by squaring. This is the valuation pattern of the radial fold.

The same $n$ short seed rows suffice for the correction on **all** the infinitely many columns. It vanishes at $t+s<H$ by support and at $t+s=H$ by equality of the two extreme bits. Hence at most $\max(0,n-2)$ residues per $H$ require any correction. One can choose $H/n$ arbitrarily large. Rank can still reside in this tiny set.

**Exact criterion.** For every nonperiodic binary word in the sense of failing eventual periodicity, the matrix on the right of (3) has rank $n$ on every such test, even after discarding an arbitrary finite initial interval of durations. Otherwise a row relation would give a monic recurrence of order at most $n-1$ for the tail of $\Delta_H c$. Multiplying by $1+S^H$, where $S$ shifts by one, gives a recurrence for $c$. A finite-state binary recurrence is eventually periodic. Conversely for an eventual period $p$ and $H$ beyond onset the rank is at most $p$. Thus unbounded ranks of the paired differences in (3), or equivalently of the corrected table in (4), are necessary and sufficient for the single seed. Taking arbitrarily sparse $n$ is allowed. The number of duration columns needed at a given $n$ is not bounded by this argument.

**Why small uncorrected rank is the wrong target on a crossing.** Even the correction array in (4) has rank at least $\lfloor (n-1)/2\rfloor$ when the full duration range is used. Take $k=4$ with $\epsilon_4+\epsilon_5=1$. For each even $2\le b<n$ take $s=H-b+1$ and rows at the same list of even dates. All rows before $b$ give zero. At $t=b$ the two outermost positions of the original row contribute equally, and the first inward bits contribute with coefficient one. The western inward bit is one, and the eastern one toggles each step from zero, hence is zero at even $b$. Thus the diagonal is one. This gives a full triangular minor. In particular under any fixed eventual period $p$, the **uncorrected** differences of the black-black currents would themselves have rank at least $\lfloor(n-1)/2\rfloor-p$ at all sufficiently late scales. Rank growth alone in those differences cannot serve as the transfer argument.

The opposite implication from dropping all crossings also fails for abstract binary words. Take ones at powers of two. For $l=kH+s$ with $k\ge1$ and $s+t<H$, a power of two at either compared address requires $s=t=0$. If we also include $s+t=H$, the only possible nonzero rows of the complete columns with $s+n-1\le H$ are the first and the last. Yet the gaps between ones are unbounded. This illustrates why one must keep the residual addresses.

## Finite-exact sample

Here $H=4n$. The first two columns of results are the current arrays of (2). The final column uses $n$ rows of (3) with $H\le l<H+2n$. It is a finite test of the transfer.

| $n$ | Rank $C$ | Rank $U$ | Rank after (3) |
|---:|---:|---:|---:|
| 2 | 3 | 3 | 2 |
| 4 | 4 | 5 | 4 |
| 8 | 8 | 9 | 8 |
| 16 | 17 | 17 | 16 |
| 32 | 33 | 33 | 32 |
| 64 | 65 | 65 | 64 |
| 128 | 127 | 129 | 128 |
| 256 | 257 | 257 | 256 |
| 512 | 513 | 513 | 512 |

The [checker](rule30_center_strips.py) builds the actual seed, checks both displacement identities against the two products, uses binary elimination and checks the paired shifts. Run from this directory with Python 3.10 or newer.

~~~sh
python3 -B rule30_center_strips.py
python3 -O -B rule30_center_strips.py
~~~

## A second implementation of the transferred entries

The concurrent [thirty-product flip decoder](../../../research/rule30-rank-flip.md) gives a strictly eastern implementation of the **same** corrected table. Its local function $\Phi(Y_j)$ equals $c_j+ c_{j+1}$ for $j\ge1$. Therefore each entry of (3) and (4) equals
$$
                 \sum_{j=l+t}^{l+t+H-1}\Phi(Y_j)\pmod2 .
$$
This retains the alignments of products across time. Large ranks of the raw eastern products alone do not suffice, as the [period-64 controlled history](../../../research/rule30-rank-barrier.md) illustrates. The three-lag [Fibonacci tree](RULE30-NIM-FIBONACCI-LAGS.md) and the concurrent [single rational direction theorem](../../../research/rule30-rank-fibonacci.md) also operate on decoded differences. The displacement proof of (2) explains a separate obstruction even with the true left edge and no artificial exterior.
