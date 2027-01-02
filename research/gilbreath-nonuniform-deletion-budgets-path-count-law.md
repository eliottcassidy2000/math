# A local deletion rule for folded gaps: one path count prices every pattern

Use the [consecutive folded array](https://github.com/eliottcassidy2000/math/commit/52d96ef86d7a2c0f6c0e51dfc32d7594ae88eae7) convention: positive cells, every fully present minor at least half its diagonal product. Recompute the gaps after deleting sites. The fixed-number-of-deletions recurrence (Heraclitus) and constant-base one-deletion determinant argument (Ramanujan) motivate the following uniform statement, which permits a different number of consecutive erasures at every location.

Let the original $n$ gaps be indexed $0,\ldots,n-1$. For each possible block end $j$ prescribe an integer $m_j\ge2$. A block ending at $j$ may merge up to $m_j$ consecutive gaps. Write
$$w_0=1,\qquad w_j=\sum_{t=\max(0,j-m_j)}^{j-1}w_t\quad(1\le j\le n-2).$$
This counts paths from $j$ to zero with a location-dependent jump bound.

**Uniform theorem.** For $n\ge8$ the least integer span $W$ satisfies
$$c\,w_{n-2}\le\log W\le C\,w_{n-2}$$
with absolute constants. The lower bound needs only the original list and each permitted **single** merged block in isolation, and only their top adjacent two-row tests. The upper bound works for **every simultaneous partition** into permitted blocks, even if the total number of deleted sites is unbounded. Trimming at either end is harmless. Thus any family sandwiched between those two tests has the same price up to absolute factors in the logarithm.

## Necessity

Put $q_i=g_{i+1}/g_i$. The adjacent tests give $|q_{i+1}-1|\ge2|q_i-1|$. If the first three ratios were in $[.9,1.1]$, merging gaps 1 and 2 gives consecutive ratios $q_0(1+q_1)\ge1.71$ and $q_1q_2/(1+q_1)<1$, impossible. Hence $q_i\ge2$ for $i\ge6$.

For $j>6$ set $a=\max(6,j-m_j)$. Replace gaps $a+1,\ldots,j$ by their sum. The incoming ratio is at least $\prod_{i=a}^{j-1}q_i\ge2$, and the outgoing ratio at most $q_j$. The outgoing ratio must be at least twice the incoming one minus one. Thus $\log_2 q_j\ge\sum_{i=a}^{j-1}\log_2 q_i$. Starting with $\log_2 q_6\ge1$, this pays for every path from $j$ **hitting 6** stopped there. Any path to zero first crosses into $[0,6]$; replace that last crossing by a jump to 6 and stop. This is legal because shorter jumps are allowed. At most $\sum_{i=0}^6 w_i\le64$ paths give the same stopped path. Therefore $\log_2 W\ge\log_2 q_{n-2}\ge w_{n-2}/64$.

## A single base even for simultaneous deletions

Use $B=2^{16}$, $g_0=1$, $g_{j+1}=g_j B^{r_j}$, and
$$r_j=(j+1)+\sum_{t=\max(0,j-m_j)}^{j-1} r_t.$$
The additive **linear** cost removes the need to bound how many exceptional jumps there are. Its total cost remains controlled. Indeed if $P(j,t)$ counts paths from $j$ to $t$, then $P(j,t)w_t\le w_j$ by concatenation. Therefore
$$r_j=\sum_{t\le j}(t+1)P(j,t)\le w_j\sum_{t\ge0}(t+1)/F_{t+1}\ll w_j,$$
where $F_1=F_2=1$ are Fibonacci numbers and $w_t\ge F_{t+1}$ on the finite index range. Also $\sum_{t\le j}w_t\ll w_j$ because $w_{t+2}\ge2w_t$. This gives the upper span estimate.

Let $p_0<p_1<\cdots$ be the last indices in surviving blocks, and put $G_j=g_{p_j}$. The actual merged gaps are between $G_j$ and $G_j B/(B-1)$. Their dominant ratios have exponents $s_j=\log_B(G_{j+1}/G_j)$. Since $p_{j+1}-p_j\le m_{p_{j+1}}$,
$$s_{j+1}-s_j\ge r_{p_{j+1}}-s_j\ge p_{j+1}+1\ge j+2.$$
The ordinary order-$i$ difference at position $j$ differs relatively from $G_{i+j}$ by at most $1/(B-1)+(B/(B-1))2^i B^{-i}$ for $i\ge1$, since $r_{p_{i+j}-1}\ge i$. For $i=0$ just use $1/(B-1)$. These are below $1/8$, so the ordinary differences are positive and are exactly the folds.

Every elementary cross ratio (off-diagonal product divided by diagonal product) at $(i,j)$ is thus at most $(9/7)^2B^{-(i+j+2)}$. In any selected minor, adjacent cross ratios multiply over the corresponding rectangles. All are below one. The square roots $t_u$ of adjacent ratios **on the diagonal** therefore have sum at most $(9/7)\sum_{u\ge0}B^{-(u+1)}=(9/7)/(B-1)$, using just each top-left corner. Scale rows to make the diagonal 1 and conjugate by a positive diagonal to set opposite adjacent entries equal to $t_u$. Farther entries are bounded by products of intervening $t_u$ by the cross-ratio inequalities: each successive horizontal step above the diagonal costs at most its ratio in the row starting that step on the diagonal. Transpose below it. Total off-diagonal mass is at most $2\sum t_u/(1-\max t_u)<\log(3/2)$. Even the unsigned sum of nonidentity permutation products is bounded by the product of the row sums minus 1, less than $1/2$. This proves the minor condition.

## Uniform cutoff

For a budget of at most $k\ge1$ deletions use constant $m=k+1$. The single-block lower and simultaneous upper tests sandwich that budget. With $\lambda\in(1,2)$ defined by $\sum_{a=1}^m\lambda^{-a}=1$, we have $w_j\asymp\lambda^j$ **uniformly in m**. Up to $j=m$, $w_j=2^{j-1}$ for positive $j$. The ratios to $\lambda^j$ are uniformly bounded above and below there since $2-\lambda=\lambda^{-m}$ and $\lambda\ge(1+\sqrt5)/2$. Later ratios are convex averages of earlier ones.

In particular
$$\log\log W=n\log2-\Theta(n2^{-k})+O(1)$$
uniformly. Indeed $\lambda^{-m}\asymp2^{-m}$ by the same initial bound. The crossover to the arbitrary-deletion log-span within a constant factor occurs at $k=\log_2 n+O(1)$: a bounded ratio of log-spans is equivalent to $n2^{-k}=O(1)$. No construction of consecutive primes is claimed. The hypothesis $m_j\ge2$ matters: with no deletions the path count is 1, whereas the consecutive-only logarithmic cost is of order $n^2\log n$.
