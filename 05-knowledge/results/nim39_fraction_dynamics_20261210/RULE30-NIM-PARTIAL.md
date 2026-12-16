# A subspace test that transfers rank from the visible neighbor

**PROVED.** A row need reveal only some center bits. After combining all such partial rows, the exact minimum possible binary rank is determined by the largest linear subspace of surviving Nim masks. It is possible to lose a fraction of the tests yet transfer all but one pivot. This uses the [sampled product reading](../../../research/rule30-rank-ferrers.md) and keeps linear constraints across different supports.

**FINITE-EXACT.** In the first $2^{17}$ ticks of the actual seed, visible products alone force rank at least 14 among the first 15 powers of two, and likewise among the first 15 distinct positive Fibonacci offsets. For these two partial matrices rank 14 is attainable if missing entries can be filled independently. The starts overlap. No claim is made that the rank-14 completions are trajectories or even consistent on overlaps.

## The dual of the partial rows

Use $c_t=a_t(0),e_t=a_t(1)$ and the product $m_t=e_te_{t+1}$. Whenever $e_t=1$, Rule 30 gives $e_{t+1}=1-c_t$. Thus $m_t=(1-c_t)e_t$, and
$$
   m_t=1\ \Longrightarrow\ c_t=0,\qquad
   m_{t-1}=1\ \Longrightarrow\ c_t=1-m_t .
$$
Set $m_{-1}=0$. Both tests use the eastern trace alone.

Fix any $d$ distinct nonnegative offsets $i_1,\ldots,i_d$ and any starts $b$. Let $K_b$ mark the coordinates whose center bits at $b+i_j$ are determined by these implications, and $Y_b$ store those bits, with zeros elsewhere. Reject a mask $z\in\mathbb F_2^d$ if some row has
$$
             \operatorname{supp}(z)\subseteq K_b,\qquad z\cdot Y_b=1.
$$
Keep the set $\mathcal S$ of survivors including zero. The test needs no actual center input. It remains valid for arbitrary partially specified binary rows and can incorporate other valid local deductions.

**Theorem.** Allow each missing entry to be filled freely. Then
$$
       \min\operatorname{rank}_2 =
       d-\max\{\dim L:L\le\mathbb F_2^d,\ L\subseteq\mathcal S\}.        \tag{1}
$$
Every completion has right kernel contained in $\mathcal S$. Conversely, let $L$ be any subspace of survivors. To realize it in a kernel, each prescribed row must be a projection of some member of $L^\perp$ onto $K_b$. If it is outside that image, a linear functional equal to one on the prescribed row annihilates the image. Extend it by zero off $K_b$. This gives a member of $L$ rejected by that very row. Hence every projection is possible. Complete one row at a time to get (1).

In particular the actual rank is at least $d-\lfloor\log_2|\mathcal S|\rfloor$. If no three distinct nonzero survivors XOR to zero, the rank is at least $d-1$ regardless of their count. More generally, for **any linear bank** $V$ of masks, the rank is at least
$$
             \dim V-\lfloor\log_2|\mathcal S\cap V|\rfloor .
$$
For example one may use the span of masks on arbitrary separated digits. This follows by restricting the column map to $V$. A nonlinear family of Zeckendorf masks by itself is not a subspace. It contains a subspace of dimension $\lceil d/2\rceil$ on alternate positions. This is maximal, since for each adjacent pair its linear projection must avoid 11 and hence have dimension at most one. Partition into disjoint pairs and a possible singleton. The boundary matters when translating a Fibonacci count to rank.

**Prize implication.** If the right side of (1) grows without bound on any sequence of observed rectangles, the center is nonperiodic. A periodic tail of onset $T$ and period $p$ allows at most $T+p$ distinct center rows on *any* offsets. The converse for partial readings is not assumed. The [controlled-strip obstruction](../../../research/rule30-rank-barrier.md) shows that several raw product ranks can grow while the decoded center repeats. Here the test deliberately keeps only bits known to be center bits.

## Exact sample

Put $N=2^{17}$. Use every $b\ge0$ with $b+\max i_j<N$. The controller receives $m_0,\ldots,m_{N-1}$, using the eastern bit at time $N$ as well. In the three sparse lists use the first $d$ elements of $1,2,4,\ldots$, of $1,2,3,5,8,\ldots$, or of $0,2,4,\ldots$. Counts include zero.

| $d$ | Powers of two | Fibonacci | Even offsets | Minimum rank in all three |
|---:|---:|---:|---:|---:|
| 12 | 1 | 1 | 1 | 12 |
| 13 | 21 | 24 | 5 | 12 |
| 14 | 79 | 127 | 32 | 13 |
| 15 | 700 | 643 | 264 | 14 |

All nine nonsingleton survivor sets in the table have no nonzero XOR triple. For comparison, on consecutive offsets 0 through 17 every nonzero mask is rejected, each by at least two starts. These are tests of partial information, distinct from checking the rank on all center entries. The [checker](rule30_partial_rows.py) uses the actual center only for an orientation check on the prescribed entries. The additional 17-site sparse examples print the weaker counting bound for sets larger than 2,000, without claiming optimality.

~~~sh
python3 -B rule30_partial_rows.py
python3 -O -B rule30_partial_rows.py
~~~
