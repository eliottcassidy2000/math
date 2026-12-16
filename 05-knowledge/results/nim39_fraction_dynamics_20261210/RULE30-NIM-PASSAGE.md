# A quiet center forces two triangular rank witnesses at the proposed period

**PROVED for the single seed.** A center repeat does more than require growth somewhere nearby. At the **original proposed lag** $p$ it forces full binary rank on two spatial arrays. The western rank bound is asymptotically at least $3.4485\log_2(N/p)$ on a long enough prefix. The eastern witness survives independently choosing a raw bit or its visible part at every site. At the very pivots that supply this rank, the adjacent black-black collision is zero in both copies.

This is a necessary condition for a periodic center. The existence of a failed rank test for all candidate periods remains **OPEN**. The [paired rank bound](RULE30-NIM-SEAMS.md) leaves an unspecified rank split. Here there are two explicit matrices and an ordered path of witnesses.

## Conventions and bounds

Write $a_t(i)$ for Rule 30 at site $i$ and time $t$ from the isolated seed at zero. Put
$$
 c_t=a_t(0),\quad M_t(i)=(1-a_t(i))a_t(i+1),\quad
 N_t(i)=a_t(i)a_t(i+1),\quad m_t=M_t(0).
$$
Write $\Delta_p X(t)=X(t)\oplus X(t+p)$. Assume $c_t=c_{t+p}$ whenever $T\le t<t+p<N$, for integers $T\ge0,p\ge1$. Every rank below is over $\mathbb F_2$. Spatial arrays have rows at dates $T\le t<N-p$ and columns $\Delta_p X_j(t)$.

1. **East.** If $N>2(T+2^d p)$, the array has full rank $d$ with any choices
$$
                   X_j(t)=a_t(j)\quad\text{or}\quad M_t(j-1),
                   \qquad 1\le j\le d.                              \tag{1}
$$
The choice may depend on $j$. One can even add to either choice an arbitrary function of the phase $t\bmod p$ and sites $0,\ldots,j-1$.
2. **West.** Choose a positive integer $B_d$ such that the $B_d+1$ starts $T+ip$, $0\le i\le B_d$, give at most $B_d$ distinct length-$d$ visible words $m$. For instance use a bound valid for all right halves for their common length-$d$ center driver. Suppose $B_d\ge1$, $B_d\ge d$ and $N>2(T+B_d p)$. Then the array has full rank $d+1$ for $X_j(t)=a_t(-j)$, $1\le j\le d+1$. Again one may add arbitrary functions of phase and the sites strictly closer to zero on the same side, including the center.
3. **Visible time shifts.** Under the western hypotheses with an extra $d$ dates, that is $N>2(T+B_dp)+d$,
$$
        (\Delta_p m(t+j))_{T\le t<N-p-d,\ 0\le j\le d}             \tag{2}
$$
has full rank $d+1$. In particular this is a test on the same bit that survives the center OR gate. There is no unknown multiple of $p$ in the matrix.

## A single pair of dates

For the eastern test choose $0\le i<j\le2^d$ so the eastern words on sites $1,\ldots,d$ at $u=T+ip$ and $v=T+jp$ coincide. For the western and temporal tests take $0\le i<j\le B_d$ giving equal length-$d$ visible words. In both cases let $q=j-i$. The centers agree through relative date $v$, since $2v<N$. In the first case the visible words match for at least $d$ dates as well, by propagating the common eastern prefix with common center and losing at most one site per tick.

Let $\tau$ be the first relative date with unequal visible bits. It exists with
$$
                            d\le\tau<v .
$$
Indeed, if the visible bits were equal throughout $0,\ldots,v-1$, then the inverse rule
$$
        a_t(-1)=c_{t+1}\oplus c_t\oplus m_t
$$
and its translates west would recover equality down through site $-v$ on the two starting rows. Only the later row is black there, by the [left-rim decoder](RULE30-NIM-SEAMS.md#proof-of-gluing). In particular **the first unequal western site at the starting dates is exactly $-(\tau+1)$**. To see the exactness, the first disagreement at site $-1$ is at $\tau$. The inverse rule one step farther west uses the next value there and the two current values to its east. Thus the first disagreement at $-j$ is at $\tau-j+1$ for $1\le j\le\tau+1$.

This already gives a unit triangular minor in the western array at lag $qp$. In (2) take relative row dates $\tau-d,\ldots,\tau$ at lag $qp$. The matrix has ones on its antidiagonal and zeros before it. All needed dates fit since $v+\tau+d<2v+d<N$.

## The eastern staircase and its missing products

In the eastern test, at $\tau$ the two centers must both be white and site 1 differs. This gives pivot 1. For $2\le j\le d$, consider the first relative tick at which **any** site in $1,\ldots,j-1$ differs. It is positive because the initial east prefixes matched. One tick earlier sites $0,\ldots,j-1$ were equal. At the next tick only $j-1$ could have become unequal in this prefix. Rule 30 forces site $j-1$ to have been white in both copies and site $j$ to have differed. Take that earlier tick as pivot $j$. Pivot dates decrease strictly with $j$, since a difference at $j$ has already occurred by the time of pivot $j$.

At pivot $j$ every earlier column of (1) agrees and column $j$ differs for **both** choices. The lower sites and phase are identical, so the extra functions in (1) cancel. This proves unit triangularity simultaneously for all choices. But at exactly this tick
$$
 N_{u+t}(j-1)=N_{v+t}(j-1)=0,\qquad
 M_{u+t}(j-1)\oplus M_{v+t}(j-1)=1 .
$$
The mixed product sees the passage of a discrepancy through a white site. The black-black product erases it. This rules out a direct pivot-by-pivot transfer to that product. It does not rule out recovering rank after a time delay, as in the concurrent [moving product test](../../../research/rule30-rank-neighbor.md).

The two sides even fit together. In the eastern test keep the first $b$ western pivots and the eastern pivots $b+1,\ldots,d$, for any $0\le b\le d$. The latter occur at relative dates at most $\tau-b$, before the first unequal site in the retained west prefix. So the two diagonal blocks are triangular with one off-diagonal block zero. This gives full rank for every such choice. Reversing which positions are retained would require controlling the waits between eastern advances.

## Returning to the original period

All the constructed minors first use lag $qp$. But
$$
             \Delta_{qp} X(t)=\bigoplus_{i=0}^{q-1}\Delta_p X(t+ip).
$$
Thus the rows of every minor lie in the row space of the original lag-$p$ matrix. The same identity applies to the shifted columns in (2). The required last dates before shifting by $p$ are at most $v+\tau-p<N-p$, or at most $v+\tau-p<N-p-d$ in (2). This proves the full-rank assertions at $p$ itself. The triangularity is asserted for sums of rows.

## How the west gets a longer staircase

With a common center driver, a zero run of length $l$ admits at most $l+1$ visible patterns. For the elementary bound [by zero runs](../cauchy_rule30_zero_run_boundary_capacity_20261211.md), take the product over runs. The run lengths plus one use at most $d+1$ places including separators, so the product is at most $3^{(d+1)/3}$ by $k\le3^{k/3}$ for positive integers. A sharper driver-specific bound follows from the [sliding observer and its Fibonacci chains](RULE30-NIM-RESET-FIBONACCI.md).

For the uniform estimate use the certified $q=\infty,L=6$ row of the [seven-site moment theorem](../../../research/rule30-eastern-moments.md). It gives a bound $C(167/50)^{d/6}$ on all visible-word counts for every fixed center driver of length $d$, with absolute $C$. Round up and take the maximum with $d$. Consequently with $Y=(N-2T)/p\to\infty$, the west and time tests have full column rank through
$$
                d=\frac{6}{\log_2(167/50)}\log_2 Y-O(1).
$$
The coefficient is $3.4485769\ldots$. One may take the elementary bound instead if an explicit finite size is needed without an implicit constant. Even a hypothetical periodic center therefore forces increasingly many independent shifts of its masked neighbor on every sufficiently long prefix.

The two tests ask for **one rank loss**, rather than estimates of many correlations. To exclude every eventual period it would suffice to violate any of the bounds along windows with $T$ tending to infinity and $p$ eventually divisible by every fixed integer, for example $p=F_{j!}$ as in the [Zeckendorf sign test](RULE30-NIM-FIBERS.md). All size conditions still apply. No such infinite sequence of violations has been obtained.
