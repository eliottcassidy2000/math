# Consecutive prime packets with a real toll on every step and zero binary masks

**PROVED using the short-interval sieve inputs below.** Fix $7/12<\tau<1$ and $0<\delta<1$. Put $L=\log X$, $J=\log_2 L$, $k=\lfloor\sqrt J\rfloor$, $r=\lfloor\delta\sqrt J/2\rfloor$, $R=2^r$. For all sufficiently large $X$ and every integer $1\le M\le L^{1-\delta}$ there are $X^{\tau-o(1)}$ disjoint strings in $[X,X+X^\tau]$, each with at least $c_\tau\log J$ **consecutive actual primes**. In each string:

* All prime labels coincide modulo $2MR$. Every positive-depth difference of the prime row, after halving, is a positive multiple of $MR$. Every binary height and every binary payment is zero.
* Every difference row is strictly increasing as long as two sites remain. The larger-parent winner of every subtriangle expands to the left and pays at every step. In particular at each of the middle gaps **any** winning path starting there and continuing for a quarter of the string length pays throughout that time, even in a larger surrounding triangle.
* If $g_i=(p_{i+1}-p_i)/2$ within the string and $D$ takes adjacent absolute differences, there are increasing integers $j_i$ such that
$$
                  v_2((D^tg)_i)=v_2(M)+rj_i                        \tag{1}
$$
for every defined cell. Thus precision is constant down each column. Along a winner the valuation of successive bills **decreases by at least $r$ bits per step**, while the integer height decreases by actual positive amounts.
* Split the string into two disjoint equal-length subwords in order, omitting a middle label if needed. They have the same residue at every corresponding prime vertex modulo $2MR$, the same strict comparison directions, the same paid dates and hence the same sum of the Nim weights of the dates. Yet every bill in the later triangle is larger than every bill in the earlier one by a factor at least $R/2$. All paired fourth-power ratios from the [Petersen test](GILBREATH-PETERSEN-REPAIR.md) are one modulo $2^{v_2(M)+r+3}$, even on the complete graph.

Taking $M$ to be the largest power of two within the bound gives agreement on at least $(1-\delta)\log_2\log X$ binary digits of the labels. These are positive versus larger positive tolls. The [finite prime twins](GILBREATH-EIGHT-TWINS.md) instead distinguish zero from positive.

## A bank of offsets with two endpoints doing different jobs

Combine the [growing-modulus offset construction](../../../research/weil-gilbreath-growing-modulus-short-cluster-zero-runs.md) with the [fixed-size increasing prime triangles](../../../research/gilbreath_all_hot_short_interval_packets_uniform_height_and_modulus.md). The new choice uses powers of two for both admissibility and an exact valuation. Take
$$
                  b_i=2M R^i,\qquad 1\le i\le k .
$$
Every prime dividing $2M$ sees just zero. Every other prime misses zero, since $R$ is a power of two. Thus the offsets are admissible. The largest is at most $2L^{1-\delta/2}$, eventually below $L/k^2$.

Here are the changes to [the consecutive-survivor lemma, §§1–2](../../../research/gilbreath-growing-depth-local-gcd.md). Use its same $x=\lceil X\rceil$, $H=x^\tau/2$, integer translations in $[x,x+H)$, exceptional prime convention, and slope one. The distribution estimate there is uniform over all translated intervals of length at most $H+2$ inside $[x,2x]$. Our offsets are $o(H)$ and fit inside the same prime-value interval. For [Maynard, Theorem 3.1 with the consecutive clause](https://compositio.nl/Content/prize2018_maynard.pdf#page=4) we have $k\le(\log x)^{1/5}$ and the required shift bound. The summed progression error $O(X^\tau\exp(-cL^{1/4}))$ with a logarithmic factor still beats the required relative saving since $k^2\log L=O((\log L)^2)$. The two integer hypotheses and positive density are unchanged. We obtain
$$
            \gg H(\log x)^{-k}\exp(-Ck^5)=X^{\tau-o(1)}
$$
translations giving at least $c\log k$ consecutive hits. Even though the locations are unknown, sharing a prime forces a difference of two offsets, giving at most $k^2$ conflicting translation values per chosen string. Greedy disjoint extraction preserves the exponent. Retain an even number of hits of order $\log J$.

For such a string write $p_i=n+2M R^{j_i}$ in increasing order. For every $1\le d$ below its length, the signed difference of the prime row divided by two is
$$
        M\sum_{a=0}^d(-1)^{d-a}\binom da R^{j_{i+a}} .
$$
At the **right** endpoint the last term dominates. All lower terms together cost at most $2^d/R$ of that term, which is $o(1)$ since $d=O(\log J)$ and $r\asymp_\delta\sqrt J$. Thus all these signed differences are positive, and induction identifies them with the absolute differences. In particular every row is strictly increasing, and each cell lies between one half and three halves of its last term. At the **left** endpoint the first coefficient is a unit. Dividing by $MR^{j_i}$ leaves an odd integer, proving (1).

When extending left the skipped cell also moves its left index down one at each successive date. Its valuation therefore drops as stated. A source at distance at least $d$ gaps from both ends cannot leave the packet in $d$ steps, so no choice outside the packet can prevent those charges on a continuing winner. For two disjoint ordered subwords the smallest final exponent in a gap of the second exceeds the largest exponent in the first by at least two. The factor $R^2/3$ suffices for the asserted $R/2$. Finally $p_j/p_i\equiv1\bmod 2^{v_2(M)+r+1}$, so taking fourth powers gains two bits.

**Boundary.** These packets are necessarily avoided by a source eight for large $X$. No coverage of all possible sources follows from their abundance. They show why an unsigned binary count can understate actual losses even on arbitrarily long consecutive-prime paths, with every turn and the entire comparison pattern fixed.

