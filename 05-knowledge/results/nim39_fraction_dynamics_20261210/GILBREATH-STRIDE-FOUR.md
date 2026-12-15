# Every first failure through prime endpoint $10^{16}$ would need a source at least eight

**FINITE-EXACT using the cited span and primality bounds and the inherited integer grid.** Put $q_0=3,q_1=5,\ldots$ for consecutive odd primes, $g_i=(q_{i+1}-q_i)/2$, $Dg_i=|g_{i+1}-g_i|$. Assume $W_n=(D^ng)_0=h\ge2$ and all preceding wall values are binary. Trace the larger parent of each positive winning cell until a source $G=g_a$ on the top row. Then
$$
                  q_{n+1}\le10^{16}\quad\Longrightarrow\quad G\ge8.
$$
This excludes **all** timings, directions and terminal heights from sources through seven, including both $6,4,3,2$ and $6,5,4,3,2$. It leaves the general conjecture open even inside this finite range.

## A uniform distance for reconstructed orientations

Use the bands, endpoints $X$, $S=2^e$, $R=2^{\lfloor e/2\rfloor+3}$ and two inherited facts from [the original sparse grids, §§1–4](../../../research/gilbreath-six-sparse-grids.md).

* There is no first failure through endpoint 1,742,579. In each subsequent band the last earlier wall one $s$ satisfies $s\ge S$.
* Every $S$-gap packet through $X$ contains a complete row-$R$ cone of integer height **one**.

Here is the additional property from the new grid below. Write $b_i=g_i\bmod2$.

* Every $R$-gap packet through $X$ contains $b_i\ne b_{i+4}$ with both gaps internal.

Let $J=h+1\ge3$. The terminal $s+1$ gaps support the selected $J$ at row $s$, and the last strict drop, to $h$, occurs at row $s+1$. Write $k$ for the date of entry into $J$, including $k=0$ if $G=J$. By the [constant-height lemma](../../../research/gilbreath-six-sparse-grids.md#1-the-two-incompatible-intervals) row $k$ on this terminal packet is zero modulo $J$. Suppose either $k\le R$ or the incoming height at row $k-1$ is even and was entered by row four. In the latter case the incoming core of $k$ gaps has row $r$ entirely even for some $0\le r\le4$, by the same lemma. Thus $(1+\mathrm{shift})^4 b=0$ on the core.

More generally consider any candidate on the fixed ordered bins $q_i=6K_i-1+2z_i$ of the final $s+2$ vertices, with strictly increasing labels. These vertices are all above 3. Impose the terminal divisibility test, and if $k>R$ impose the period-four core test at any offset. The number of positions at which its signs disagree with the real primes is at least
$$
 \begin{cases}
 \lfloor(s+2)/(S+1)\rfloor,& k\le R,\\
 \lfloor(k+1)/(R+1)\rfloor,& k>R .
 \end{cases}
$$
In the first case partition the terminal vertices into disjoint packets of $S+1$. If one agrees fully then all its row-$R$ cells are divisible by $J$ since $R\ge k$, contrary to the inherited integer witness. In the other case partition the core vertices into packets of $R+1$ and apply the new witness. Both bounds are positive, uniformly over entrance depths. The same discrepancies are required for arbitrary replacements of the labels. This is stronger than testing the [three seeds](GILBREATH-THREE-SEEDS.md) separately.

## Why the source bound follows

The first strict drop, if needed, occurs at row one by positivity. The only case needing analysis is $k>R$, so in particular the source exceeds $J$. Write $H$ for the height after that first drop and suppose $G\le7$. Necessarily $H>J\ge3$. Even $H=4$ is already the required incoming height. For $H=6$ one would need the consecutive gaps 7 and 1, in either order. Both are 1 modulo three, exhausting the residues modulo three in the three vertices above 3.

It remains to consider $H=5$. The first pair consists of $G$ and $G-5$, so $G$ is 6 or 7. Until leaving 5, the first differences in the support are all divisible by five. Thus all those gaps are equal to $G-5$ modulo five. Four such gaps exhaust the five residues among their vertices, impossible above 5. A support starting at 5 cannot evade this. Its first two gaps are 1 and 2. Thus the exit from 5 occurs by row three. This is the [six-origin timing argument](../../../research/gilbreath_height_six_to_two_nested_plateau_timing_20261214.md) also applied to seven. With $k>R$ the only remaining possibility is to enter 4 by row three and later pay into 3. This gives the required incoming height in every case, contradicting the distance bound.

## The new finite computation

Take $t=\log_2 R$, $A=R\lfloor0.34t\rfloor$, $m=\min(A/4,4096)$, $L=A-m$. By the [Montgomery–Vaughan span estimate used on the second grid](../../../research/gilbreath-six-sparse-grids.md#3-certify-both-packet-properties-by-regular-grids-in-prime-value), every $R$-gap packet has span greater than $A$ since $2A/\log A<R$. The first grid point $x=3+jL$ at or above its initial prime then satisfies $[x,x+m]$ contained in the packet's value interval. At every grid point from 3 through $X$ scan odd integers, keeping consecutive primes until the newest gap bit differs from the bit four gaps ago. Samples at the far end may extend beyond $X$. The witness used inside any given packet lies wholly in that packet.

The [checker](gilbreath_stride_four.cpp) uses the same first twelve prime bases and 128-bit Montgomery reduction as the original grid, within its deterministic range below $2^{54}$ by [Sorenson–Webster, Theorem 1.1](https://arxiv.org/pdf/1509.00864#page=2). The last column is the largest actual offset needed, measured in integer value from the grid point. Reproduce in this directory with

    c++ -O3 -std=c++17 -pthread gilbreath_stride_four.cpp -o /tmp/oe-stride
    /tmp/oe-stride 5

In total 54,849,021 grid points were tested.

| $e$ | Step | Margin | Count | Maximum offset |
|---:|---:|---:|---:|---:|
| 17 | 4608 | 1536 | 7409 | 362 |
| 21 | 28672 | 4096 | 22502 | 502 |
| 25 | 159744 | 4096 | 74440 | 626 |
| 29 | 651264 | 4096 | 330416 | 838 |
| 33 | 3141632 | 4096 | 595347 | 862 |
| 36 | 14675968 | 4096 | 1100423 | 1010 |
| 39 | 29356032 | 4096 | 2308096 | 1100 |
| 41 | 58716160 | 4096 | 4830607 | 1256 |
| 43 | 134213632 | 4096 | 4320450 | 1192 |
| 44 | 268431360 | 4096 | 4414148 | 1208 |
| 45 | 268431360 | 4096 | 9015693 | 1348 |
| 46 | 536866816 | 4096 | 9202896 | 1318 |
| 47 | 536866816 | 4096 | 18626594 | 1376 |
