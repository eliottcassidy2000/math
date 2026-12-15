# Odd payments from the spacing of equal prime signs

Number the odd primes from $p_0=3$. Write $z_i=\chi_4(p_i)$, $g_i=(p_{i+1}-p_i)/2$ and $A(t,i)=D^tg_i$, where $Du_i=|u_{i+1}-u_i|$. On a block of $w$ gaps beginning at $x$, a cut uses all readings supported in that block. Height three corresponds to a raw six.

The [previous question about groups of equal signs](GILBREATH-GROWING-CUTS.md#predictions-and-their-boundaries) has a rigidity condition. At a dyadic drop time $d$, if the $4$'s in a $\{1,4\}$ predecessor all came through without odd payments from a sufficiently early cut, **the stretches of ones between them have lengths divisible by $d$**. The fours visit residues mod $d$ in cyclic order. In the presence of errors one can count distinct residues that have to pay.

## What follows for consecutive primes

**PROVED using the analytic inputs below, including a cited preprint for the moving windows.** Fix small $\epsilon>0$, $0<\delta<1$, and put
$$
 B=\left\lfloor\exp(c_\epsilon\log N/\log\log N)\right\rfloor
$$
for sufficiently small $c_\epsilon>0$. Take *any* block of $w\ge\delta N$ among the first $N$ half-gaps. Suppose its row $d-1$, $1\le d\le w$, consists of an even height $h>0$ and odd letters, with at least one $h$. A leading example is the linked drop $4\to3$. On a marked $\{0,3\}$ strip at row $d$ with parent maximum four, all parents are congruent to four modulo three, so they are in $\{1,4\}$. In the general statement the odd letters need not be equal or smaller than $h$.

For $1\le r\le \min(B,d-1)$, mark each $h$ whose winner pays at least one **odd** sibling in the steps *from row $r$ to row $d-1$*. Call their number $F$. Only their own paths are used.

1. If $F=0$, then $d\le N^{17/30+\epsilon}$ and
   $$
   2^{\operatorname{popcount}(d-r)}\le N^{2/15+\epsilon}.
   \tag{1}
   $$
   In particular **dyadic $d$ must satisfy $d\le N^{2/15+\epsilon}$**. Across all these blocks, heights and initial cuts, the number of possible $d$ is at most $N^{\alpha+\epsilon}$, with $\alpha=(17/30)H_2(4/17)=0.446038\ldots$ and $H_2$ binary entropy. This applies whenever the row-$r$ cap is $h$, since a terminal $h$ then pays nothing.
2. For **dyadic $d$**, either every $h$ pays an odd sibling or the paying sites occupy at least
   $$
   c_{\epsilon,\delta}\,d N^{-2/15-\epsilon}-1
   \tag{2}
   $$
   distinct residues modulo $d$. In the latter case $d\le N^{17/30+\epsilon}$. The conclusion still holds if the other parent letters are arbitrary odd values. It uses no ceiling on the earlier rows.
3. Near the beginning of the record one can remove the alternative for the *number* paying. If $x,d\le N^{1-\delta}$ and $d$ is dyadic, then
   $$
   F+1\gg_{\epsilon,\delta}\min\{N^{\beta-\epsilon},\,d N^{-2/15-\epsilon}\},
   \qquad \beta=\sup_{\rho:\ L(\rho,\chi_4)=0,\ 0<\Re\rho<1}\Re\rho\ge\tfrac12.
   \tag{3}
   $$
   For $d>N^{17/30+\epsilon}$ all the $h$'s pay and $F\gg N^{\beta-\epsilon}$. Each charged path enters at row $r$ with height at least $h+1$. The paths may share a payment or a source.

The exponent $2/15$ in (1) concerns the **terminal time**, which can be polynomial in $N$ even though the starting cut $r$ is subpolynomial. The results do not clear the case of a late start to a plateau. The origin is only used for (3), through an independent result on equal prime signs at all shifts below.

## The inverse Pascal rule with resets

**PROVED for finite words.** Let $b_i=A(r-1,x+i)\bmod 2$, $k=d-r$, $n=w-d+1$, and $m=n+k$. The word $b$ has length $m$. For $\Delta=1+S$ over $\mathbb F_2$ with $S$ the forward shift, $y=\Delta^k b$ has length $n$. A zero of $y$ indicates an $h$. Say a zero at $p$ resets if $b_p,\ldots,b_{p+k}$ all have the same value $c_p$. The other zeros are precisely the $F$ paying sites. Indeed a reset says the whole row-$r$ cut under that $h$ is even. By the [route gcd identity (2)](GILBREATH-ROUTE-GCD.md#exact-invariant-for-arbitrary-routes), its entries are all even iff the terminal $h$ and all the skipped siblings from that cut are even. A positive terminal height has unique larger parents all the way back.

For a positive nonpower of two $k$, put
$$
 P=2^{\lceil\log_2 k\rceil},\qquad J=2^{\operatorname{popcount}(k)},\qquad
 B_s(j)=\binom js\bmod2\quad(j\ge0)
$$
and take $B_s(j)=0$ at negative arguments. This uses the [periodic Boolean code](../../../research/weil_gilbreath_parity_run_periodic_boolean_code_20261215.md) with its low-order coefficients fixed by a reset.

First suppose *all* zeros reset. From a reset at $p$ followed by $L$ ones, the input satisfies
$$
 b_{p+1+j}=c_p\oplus B_k(j)\qquad(0\le j<L+k).
 \tag{4}
$$
Indeed the first $k$ bits are prescribed, $\Delta^k B_k=1$, and each further bit is determined by one new output. If there is a next reset at $q=p+L+1$, the $k$ values $B_k(L),\ldots,B_k(L+k-1)$ are constant. Their first differences give $k-1$ initial zeros for $B_{k-1}$ shifted by $L$. Uniqueness for $\Delta^{k-1}B_{k-1}=1$ says $L$ is a period. Lucas gives its least positive period $P$. In fact $B_s$ tests inclusion of the set bits of $s$ in the index and has least period the least power of two strictly greater than $s$ for $s\ge1$. The full period works and its half fails at index $s$ minus the half-period. Therefore $P\mid L$. Since $B_k$ also has period $P$, the next constant equals $c_p$.

Consequently the zero positions advance by one modulo $P$ each time, even across a long gap. Counts in two residue classes in any subinterval differ by at most one. At a power $k\ge2$ the same proof gives $k\mid L$ but the pulse $B_k$ now has period $2k$, so the constant flips when $L/k$ is odd. At $k=1$ the flip rule follows directly. For instance $0011$ has first differences $010$. For a realization with actual integer heights at $k=3$,
$$
 D^3(0,0,0,4,3,0,0,4,0)=(4,1,1,1,1,4).
$$
The minimum positive intervening length four is attained. Adding one to the input makes it positive with no change to any positive-depth reading.

**Dyadic form.** If $d,r$ are powers of two and $r\le d/4$, then $P=d$ and $B_k(j)$ reads exactly the last $r$ positions of each length-$d$ packet. Because $(-1)^{g_i}=z_i z_{i+1}$, the earlier bit $b_i$ tests *unequal* signs at lag $r$, while a terminal $h$ tests *equal* signs at lag $d$. On each complete intervening stretch, the earlier comparison differs from its reset value on precisely the last $r$ positions of every packet. Thus the rule simultaneously constrains every such $r$ reached after a cap at an earlier row. The positions of these suffixes are nested in the same packets.

## Allowing paying sites

**PROVED.** Suppose there is at least one reset, choose its constant $c$, and let $U$ be the number of residues modulo $P$ occupied by nonreset zeros. For nonpower $k$,
$$
 \#\{i:b_i\ne c\}\ \le\ \frac{4m(1+U)}{J}.
 \tag{5}
$$
In particular the cost of repeating a defect at the same residue does not recur on the right side.

Starting from a reset $p$ and decoding rightward up to the next reset, add to (4) one pulse
$$
 B_{k-1}(j-u-1)
 \quad\text{for each nonreset zero at }a=p+1+u
 \tag{6}
$$
by XOR. This pulse has zero initial data and its $k$th difference is a point at $u$, by Pascal or direct differencing of the truncated sequence. The formula covers the first $k$ letters of the next reset as well. In absolute input coordinates $i=p+1+j$, every such pulse is supported on
$$
 i\bmod P\ \in\ a-\{v: v\text{ a bit submask of }P-k\}\pmod P.
 \tag{7}
$$
Indeed $i-a-1$ must contain the mask $k-1$, so its complement in the period is a submask of $P-k$. Reading in reverse also gives (7), since now $a+k-i-1$ must contain $k-1$, hence equals $k-1$ plus such a submask modulo $P$. The size per residue is $P/2^{\operatorname{popcount}(k-1)}\le 2P/J$.

If successive reset constants differ, the $k$ initial bits of the new reset, all opposite to the old constant, must lie in the union of the support of (4) and (7). Thus $P/2<k\le P(1+2U)/J$, which already proves (5). Otherwise all reset constants are $c$. Decode each interval rightward from the preceding reset, the final tail likewise, and the left tail in reverse from the first reset. Outside (7), the only possible deviations come from (4). Any length-$t$ prefix of $B_k$ has weight at most $t/J$. For a uniform index in a period, setting all the bits of $k$ gives the uniform distribution on the support and never decreases the index. This bounds a partial period, and full periods give equality. Partition at the reset indices, assigning the input positions strictly between consecutive resets to the earlier one. The right tail includes the final $k$ input bits. Reading the left tail back from the far end of the first reset can cost $k$ additional initial bits. Thus these base pulses contribute at most $(m+k)/J$. Within (7) at most $2PU\lceil m/P\rceil/J\le4mU/J$ sites are possible, since $m> P/2$. This proves (5).

## From residues to the exponents

Use [deep prime markers, assertions 1 and 2](GILBREATH-DEEP-MARKERS.md), proved there using the cited analytic inputs including Chen–Gupta–Li, Theorem 1.2, v2, a preprint. Take a smaller slack $\eta>0$ than $\epsilon$ and choose $c_\epsilon$ small enough to allow cuts through $2B+2$. Every such row in a linear block has $\gg_{\eta,\delta}N^{13/15-\eta}$ entries of **each** parity, by packing disjoint supports. A single reset forces $k+1$ consecutive equal bits in row $r-1$, covering $d$ top gaps. Therefore $d<N^{17/30+\eta}$ up to rounding by the every-block assertion. Equation (5) gives
$$
 1+U\gg_{\eta,\delta} J N^{-2/15-\eta}.
 \tag{8}
$$
For $F=0$ this proves (1), with the power-of-two case $J=2$ automatic. The admissible $k$ have at most $(17/30+\eta)\log_2 N+O(1)$ binary digits and at most $(2/15+\eta)\log_2 N+O(1)$ ones. Summing the binomial tail and multiplying by $B=N^{o(1)}$ possible starts proves the entropy assertion on shrinking $\eta$.

For dyadic $d$ choose a power of two $R\in[r,2r)$ and repeat the argument at starting cut $R+1$. An old reset remains a reset, now with constant zero in row $R$, and the set of paying sites can only shrink. When $d\ge4R$ and $R\ge2$, the new $k=d-1-R$ has $P=d$ and $J=d/2$ by binary complementation. At $R=1$ the same holds for $d\ge8$. In these coordinates each bad residue can affect only the four residues $a,a-1,a-R,a-R-1$ by (7) for $R\ge2$; at $R=1$ the submasks of $2$ give just two. The omitted small $d=O(B)$ satisfy (2) trivially. This proves (2), and the dyadic case of (1).

There is a further distinction at a dyadic *starting* cut $r$. If even one reset has constant one, then the left side of (5) with $c=1$ counts equal prime signs at lag $r$. The [moving equal-pair bound](GILBREATH-DEEP-EXTENSION.md) gives $\gg wr/R(r)$ such signs even on a block of width $w\ge N^{17/30+\epsilon}$, with $R(r)$ as defined there. Thus for dyadic $d\ge4r$,
$$
 1+U\gg_\epsilon d/R(r).
$$
In particular if $r=\exp(o(\log N/\log\log N))$ and $F=0$, then $d=N^{o(1)}$ in this case. At a cap four on row $r$ with preceding cap five, a winning four born from five has this odd constant, provided it survives to the terminal four. Its first sibling was one, and every entry at row $r-1$ under the terminal four has that same parity.

## A single prime prefix works for all the shifts

**PROVED using the existing unconditional spectral estimate.** For every fixed $0<\delta<1$ and $\epsilon>0$, for all large $N$ there is an $n\le N$ and a sign $\sigma$ with the following simultaneous property. For *every* $x,d\le N^{1-\delta}$ with $x\ge0,d\ge1$, at least $\gg_{\epsilon,\delta} N^{\beta-\epsilon}$ disjoint pairs at lag $d$ in $[x,n)$ have both signs $\sigma$. Even if the lag can change after each pair of adjacent equal-length blocks, the same lower bound holds for the total among the chosen pairs, so long as the omitted initial segment has length $O(N^{1-\delta})$ and each block is paired position by position with its neighbor. Disjointness is within a given choice of pairing.

Indeed set $S(t)=\sum_{i<t}z_i$. The [localized spectral filter, §§1–3](../../../research/gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md) at slope zero gives
$$
 \max_{t\le N}|S(t)|\ge N^{\beta-\eta},\qquad
 |S(t)|\ll_\eta (t+1)^{\beta+\eta}.
 \tag{9}
$$
For the lower estimate, failure would give $|\theta(u,\chi_4)|\ll N^{\beta-\eta}\log(2N)$ for all $u\le N$ by partial summation. Choose $1-\eta/(2\beta)<a<b<1$. On $a\log N\le y\le b\log N$ this gives $e^{-\beta y}\theta(e^y,\chi_4)=O(N^{-\eta/3})$, which the filter rules out even when the supremum is unattained. At $\beta=1/2$ its retained term is the contribution of prime squares. The upper bound is the prime rank bound of §1. This uses less than the full varying-slope input to the [periodic erasure theorem](../../../research/gilbreath_prime_sign_periodic_erasure_bound_20261214.md).

Choose $\eta<\epsilon$ so that $(1-\delta)(\beta+\eta)<\beta-\eta$. Maximize $|S(n)|$ and take $\sigma=\operatorname{sgn} S(n)$. Leaving any prefix $[0,u)$ of length $O(N^{1-\delta})$ has cost $o(|S(n)|)$ by (9). Every complete pairing of the rest contributes twice the excess of $\sigma,\sigma$ pairs over $-\sigma,-\sigma$ pairs to the oriented sum. For fixed lag $d$ take $u=x+((n-x)\bmod 2d)$ and pair each block of $2d$ from $u$ onward across its midpoint. This proves the assertion. In contrast, charging every equal pair as a defect of a period-$2d$ template would incur a possible $N/d$ propagation loss.

Apply this statement with the upper rank replaced by $\lfloor\delta N\rfloor$ and a smaller power saving on the shifts so the common prefix ends in the given linear block after discarding $[0,x)$. At dyadic $d$ all these pairs mark $h$'s. If none reset, they all pay. Otherwise use (2). This proves (3).

## Finite check and scope

**FINITE-EXACT.** Run `python3 -B gilbreath_prime_runs.py` in this directory. The [checker](gilbreath_prime_runs.py) tests all 1,835,012 nonzero depths below the lengths of binary words of lengths two through sixteen. Of these word-depth pairs, 424,340 have at least one reset and 144,220 have a reset with no paying sites. It tests the spacing, pulse, support and error bounds. Independently, on all length-seven integer words over $0,1,2,3,4$ it checks 367,440 positive even winners for the odd-payment criterion from row one. On the first 65,536 odd primes the maximal absolute sign sum is first reached at length 62,110 with negative sign. With $x=256$ the common prefix bound from the pairing proof certifies at least 63 disjoint negative pairs at every shift from one through 256. The actual minimum with those pairings is 6,611. These figures do not test the asymptotic cutoff.

**OPEN.** The gap between many paying terminal paths and one path paying many times remains. In particular (3) does not add up the tolls on the unique winner of a later apex. The nonpower case of (1) can permit sparse binary times far larger than the dyadic bound. Neither the staircase nor Gilbreath follows from these results.
