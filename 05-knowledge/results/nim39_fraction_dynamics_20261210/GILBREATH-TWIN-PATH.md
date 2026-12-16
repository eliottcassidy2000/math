# Prime twins, the price of a missing source, and a uniform entrance-depth rank bound

**PROVED.** At an even first failure suppose the selected winner pays on dates $1,2,k,s+1$, with an even height from row two to the payment at $k$, for example $6\to5\to4\to3\to2$. For **every** entrance depth $k>2$ there is a rank test on the actual terminal strip. For $n\ge268,599,296$ and $u=n-s\le16,384$, each of two binary tables (odd drivers and even markers) on dates $k,\ldots,s-1$ has rank at least **8,191**. In particular every prediction of rank $r<8191$ misses at least $8191-r$ sites in distinct blocks and residues. These are predicted marker or driver bits. A mismatch alone need not be a payment on the selected winner.

The [2 versus 42 twins](GILBREATH-DECIMAL-PRODUCT.md) charge too much to carry that four-unit winner. Another pair of **actual consecutive-prime windows** does realize its directions, tolls and an unpaid odd turn with equal reconstructed prime signs, yet gives terminal heights 2 and 4. A pair of fifth-power products separates them. The first-failure hypothesis excludes both windows.

## What the winner actually pays

Write $g_i=(p_{i+1}-p_i)/2$ for half-gaps of odd primes, $A(t,i)=(D^tg)_i$, $Dg_i=|g_i-g_{i+1}|$, $W_t=A(t,0)$ and $f_i=(p_i-1)/2\bmod2$. Trace a positive apex back to the larger parent. Going forward each step pays the smaller parent's height.

In the [four-gap exchange chamber](../../../research/gilbreath_four_gap_full_sign_chambers_mod10_sharp_84_20261215.md), now in half-gap units, put $h=d-a$, $x=c-b$ with $0<h<x<b-d$. From the common source $c$ the words $(a,b,c,d)$ and $(d,b,c,a)$ pay respectively
$$
       (d,x,b-a-x),\qquad (a,x,b-d-x).
$$
Indeed the winning row-one cell is $c-d$ or $c-a$, beating $x$ at the next step. The smaller row-two cell on the other side gives the last toll. The two changed bills each differ by $h$ on the **same winner**. Agreement of all prime endings entails $5\mid h$, so both row-two winners exceed $x\ge6$. Neither is the four immediately before a unit switch to three. The specific pair pays $(12,11,12)$ and $(2,11,2)$, giving half-heights 1 and 21. Even following the second apex in its actual prime neighborhood, all branches through it have fallen below two by row 20. One lasts at height two through row 19.

## Removing the assumption that the source is given

**PROVED for any fixed winning directions at any cut.** With the cut parities supplied, the apex and every paid sibling have determined parities, by binary Pascal propagation. Let $L$ be the number of odd siblings plus the least **positive** lift of the apex parity (one or two). Then the source equals
$$
                       L+2\left(e_0+\sum_j e_j\right),
$$
where $e_0$ counts extra pairs in the apex and $e_j$ those in the corresponding bill. A realization with only unit payments and apex at most two has minimum source $L$. Consequently a competing realization with source at most $L+1$ has exactly the same payments and apex, regardless of the internal comparisons. At fixed source $L+2e$, the possible excess lists on a depth-$d$ cut number at most $\binom{e+d}d$. This identity applies at arbitrary entrance depth.

Here are two ways to bound or read the source.

* With prime labels congruent pointwise modulo $2m$, $m$ even, and equal span, a source can increase by at most $m\sum_{i\ne j}\lfloor(g_i-1)/m\rfloor$, where $j$ is the source. Each other gap must stay positive in its class. In particular an isolated crest with all others at most $m$ has no room to increase. Combine with the preceding lower bound. For odd $m$ the same conclusion holds given full comparison signs, each positive toll at most $m$ and apex at most $m$. Then the signs fix the support of the bills, their residues and the apex residue, so all are minimum positive lifts. With full signs, the source and bills reconstruct the entire input by the [triangular route chart](../../../research/gauss_gilbreath_zero_toll_divisibility_and_unimodular_route_charts_20261213.md).
* Use three named prime labels including the endpoints $P,Q=P+2g_j$ of the source gap. Take the products with exponents $(1,5,5)$ and $(5,1,5)$ in order $P,Q,R$. They agree with the raw product modulo 40, and dividing the first by the second modulo a power of two gives $(Q/P)^4$. Given $f$, this ratio modulo 32 recovers $g_j\bmod4$. Indeed for two candidate ratios $z,z'$ agreeing modulo four, $v_2(z^4-z'^4)=v_2(z-z')+2$ for $z\ne z'$ since both $z+z'$ and $z^2+z'^2$ have valuation one. See the [all-width lift and Petersen repair](GILBREATH-PETERSEN-REPAIR.md). Thus the fourth power gives $z\bmod8$ and $g_j=(z-1)P/2$ uses only $P\bmod4$. For even $g_j$, the fourth power modulo 64 gives $g_j\bmod8$ since $4\mid z-1$. In particular a minimum six is rigid against every competing source below 14 with the latter data. This distinguishes the source size, with its position prescribed by the tested directions.

## A closer pair on actual primes

**FINITE-EXACT.** Use successive half-gaps starting at the primes below.

| Start | Half-gaps | Winner heights |
|---:|---|---|
| 416284391 | 9,16,9,5,6,1,2,1,2,7 | 6,5,4,4,4,3,3,3,3,2 |
| 634686743 | 3,4,3,9,8,1,2,3,16,9 | 8,7,6,6,6,5,5,5,5,4 |

Both have span 116, maximum half-gap 16 and prime residues $(3,1,1,3,1,1,3,3,1,1,3)$ modulo four. The selected source is at index four. The [direction word](GILBREATH-ALIGNED-LOSS.md), with one meaning addition at the right in forward time, is $111001100$. The tolls are one at dates $1,2,5,9$ and zero otherwise, with binary one-run weights $1,1,2,2$. At row seven the active height is odd and the next direction changes after a free step. From row four even the whole comparison transcript agrees. In fact writing $H=4,6$ the last rows are
$$
 (H-1,1,1,H,H,H),\ (H-2,0,H-1,0,0),\
 (H-2,H-1,H-1,0),\ (1,0,H-1),\ (1,H-1),\ (H-2).
$$
The source ratios above are 17 and 1 modulo 32. A second example, with the selected source itself the unique maximum, is given in the checker. Neither example starts at the prime 3 or has earlier wall safety.

## Why earlier safety breaks the displayed return

Use the [last-one identity](GILBREATH-FIRST-FAILURE.md). If $W_n=X-1\ge2$ is an even first failure and $s$ is the last earlier wall one, then $u=n-s$, row $s$ starts with $u$ ones followed by $X$, and the selected path to $X$ has no payments from row $k$ through $s$ after its last payment into row $k$. Hence row $k$ on $[u,n-k]$ consists of multiples of $X$ by the [route gcd](GILBREATH-ROUTE-GCD.md). Write
$$
      d_t=A(t,u),\quad q_t=A(t,u-1),\quad
      M_t=\sum_{i=0}^{u-1}\binom{u-1}i W_{t+i}.
$$
For $k\le t\le s$, $X\mid d_t$, $q_s=1$ and $q_t\equiv\pm1\bmod X$ by backward use of $q_{t+1}=|q_t-d_t|$. Also $q_t\le M_t\le2^{u-1}$ by repeated use of $A(t,i+1)\le A(t,i)+A(t+1,i)$ and early safety. Thus every even $q_t$ forces
$$
                           X-1\le M_t.
$$
If all $q_t$ are odd, the $d_t$ before $s$ are even. Pascal inversion at column $u$ implies that on the row-$k$ support only the rightmost entry is odd. The actual winner is odd and unpaid, hence follows the rightmost parent all the way back. In particular **any other movement forces $X\le2^{u-1}+1$**. This excludes both examples of the displayed pair as first failures with $u=1$ and those directions, uniformly over the entrance time.

## A cut that costs just two extra ranks

**PROVED.** Let an interval of binary labels $f_i$ include $[b,n+1]$ and an incoming interval $[a,a+k]\subseteq[b+1,n+1]$. Assume $f$ agrees on the incoming interval with a binary Newton polynomial $G$ of degree at most $\min(k,B-1)$, for dyadic $B$. A Newton polynomial of degree $k$ is a linear combination of $P_j(x)=\binom xj\bmod2$, $0\le j\le k$, with the usual periodic extension to negative arguments. Let $E$ have entry
$$
 E_{d,\omega}=\Delta^D f_b,\qquad D=dB+\omega,\quad
       k<D<n+1-b,\qquad 0\le\omega<B,
$$
zero elsewhere, with $\Delta=1+\mathrm{shift}$ over the binary field. We may instead complement all entries **inside** that date range. In every width-$B$ consecutive rectangle of $f$ inside $[b+1,n]$, the rank after XOR of neighboring rows is at most
$$
                         2\operatorname{rank}(E)+2.             \tag{1}
$$

To prove this, complementing the dates is just toggling $f_b$, outside the interval and the panel. Put $x=i-a$, $c=a-b$. Expand $f$ at $b$ by Newton interpolation, translate to $a$, then discard terms of degree at most $k$ in the translated expansion. Those terms are exactly $G$, since the remaining terms vanish on $[a,a+k]$. Thus each original impulse of order $D>k$ contributes
$$
          R_D(x)=\sum_{j>k}P_{D-j}(c)P_j(x),
$$
using zero for negative lower index. The omitted terminal impulse $D=n+1-b$ costs only a multiple of $P_k(x)$ on the panel. Indeed its untruncated value is zero there, and $D-c=n+1-a\ge k$.

Write $x=BY+y,\ c=BC+z,\ k=B\ell+v$ with least nonnegative remainders. Terms $j=B\ell+e$ contribute a multiple of $P_\ell(Y)$ depending only on $y$. For the terms $j=Bh+e$ with $h>\ell$, put
$$
                K_d(Y)=\sum_{h>\ell}P_{d-h}(C)P_h(Y).
$$
Splitting $D-j$ at the borrow $e>\omega$ and summing over $e$ gives
$$
           P_\omega(y+z)K_d(Y)+P_{B+\omega}(y+z)K_{d-1}(Y).
$$
Indeed the no-borrow and borrow sums on low digits are the two Vandermonde coefficients at $\omega,B+\omega$ of $(1+t)^{y+z}$. With $\delta=[y+z\ge B]$ the second is $\delta P_\omega(y+z)$. Pascal gives
$$
 K_d(Y+1)=K_d(Y)+K_{d-1}(Y)+P_{d-1-\ell}(C)P_\ell(Y).
$$
So, up to a multiple of the same $P_\ell(Y)$ depending only on $y$, the impulse is
$$
 P_\omega((i-b)\bmod B)\,
 K_d\big(\lfloor(i-b)/B\rfloor-C\big).
$$
This is the important single carry. In an aligned panel the sum is a product of a matrix of $K$ values, $E$, and a matrix of $P$ values. An arbitrary starting position splits columns into two carry cases, costing at most twice the rank. All the discarded cut terms together, including $P_k(x)$, use at most two row vectors in the high coordinate, from the two possible translations of $Y$. Finally $G$ is $B$-periodic and disappears on consecutive-row XOR. This proves (1).

## Application at every entrance depth

Suppose $k>r$, the larger parent entering the switch at $k$ has even height, and it paid nothing after row $r$ until the switch. Take $r<B$. Its support covers prime labels $[a,a+k]$ with $u\le a\le n+1-k$. The row-$r$ support there is even by route gcd, so $\Delta^{r+1}f=0$ throughout the available differences on that interval. Hence $G$ exists with degree at most $r$. For $b=u-1$ the table reads $q_t\bmod2$ at $D=t+1$, $k\le t\le s$. To count even $q_t$ complement the entries. Then $q_s=1$ contributes zero. To count odd $q_t$ one must retain $s$ or pay one extra rank.

For $b=u$ the incoming interval might start exactly at $b$. Formula (1) for the **uncomplemented** entries still applies since toggling is unnecessary. For the complemented entries in that case, a toggle at $a=b$ changes the degree-$k$ interpolant by $\sum_{j=0}^k P_j(x)=P_k(x-1)$, costing up to two extra ranks. A simpler uniform convention is to count just the odd $d_t$ and the even $q_t$ on $k\le t<s$. These two tables need no extra rank in any case.

**PROVED using a finite-exact input.** Take $u\le B=16,384$, $n\ge268,599,296$. The [actual prime panel](GILBREATH-TURN-RANK.md#a-prime-rectangle-common-to-every-endpoint-and-direction) at rank $B+1$ fits and has differenced rank $B$. Thus both the odd-driver and even-marker tables have rank at least $8191$, including for every $r=2<k$ in the proposed four-payment example. The opposite colors on those same dates have rank at least $8190$ by the extra costs just described. A predicted rank-$l$ table must disagree with either of the first two in at least $8191-l$ entries in distinct rows and columns. Indeed the difference has at least that rank, so a nonsingular minor has a nonzero permutation term. In particular there are at least 8,191 distinct large-mass windows $M_t\ge X-1$ in the specified blocks and residues.

At these depths **$X<2^{u-1}+1$ for $u\ge3$**. For $u=1,2$ even a single even marker is impossible at $u=1$, while equality at $u=2$ is *not* excluded by this argument. For $u\ge3$, equality forces $q_t\in\{1,2^{u-1}\}$. Each high value requires $A(t,u-2)=A(t+1,u-2)=2^{u-2}$ by equality in the safety bound. Once $q_t=1$, the next value of column $u-2$ is at most $2^{u-2}-1$ and remains so while $q$ stays one. No later high value is possible, forcing at most one odd driver before $s$, a contradiction. In particular $u=3$ forces $X=3$, independent of $k$ under these hypotheses.

**OPEN.** Rank enforces dispersed marker and driver events. An irregular driver can still generate them at no charge after the entrance date. This argument does not exclude $X=3$ in general or prove Gilbreath.

Run **python3 -B gilbreath_twin_path.py** for the two prime pairs, all branches from the 42 apex, and small exhaustive tests of the translated impulse identity.
