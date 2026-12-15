# Few separated survivors with small paid Nim weight

**PROVED using the [prime tuple bound](GILBREATH-RARE-CUTS.md) and [exit packing](GILBREATH-EXIT-PACKING.md).** Use $g_i=(p_{i+1}-p_i)/2$ from $p_0=3$ and $A(T,x)=(D^Tg)_x$ with $Dv_i=|v_{i+1}-v_i|$. A winner at a positive site follows the unique larger parent. On its way from the top to this site, let $m_i$ be the smaller parent subtracted on the step into row $i$. Write
$$
 L=\log N,\qquad \ell=\log L,\qquad r=\lfloor\ell/\log 2\rfloor,\qquad C=\frac1{2\log 2}.
$$
Logs are natural except where indicated. Work inside the triangle of the first $N$ half-gaps. Take **any one row** $r\le T<N$ and either of these kinds of selections.

* A common height $e\ge2$ with a value not divisible by $e$ between any two selected sites. For example, take one four per chosen four-run in a $\{1,4\}$ word.
* Arbitrary heights at least two for which each closed segment between selected sites has gcd one. In particular a separating one suffices.

Let $W=N$ or restrict the **top sources** of the selection to any block of $W\ge N^{17/30+\epsilon}$ consecutive gaps for fixed small $\epsilon>0$. The latter variant uses the [uniform prime window estimate](GILBREATH-ARITHMETIC-TURNS.md#progressions-in-the-two-physical-windows), including the cited preprint there. No height cap or hypothesis on density, turns, or merger of ancestors is imposed. Constants are uniform over the choices above. The bound is per row.

## Paid dates and paid Nim weight

Write $P=\#\{i:m_i>0\}$ and
$$
 V=\sum_{i:m_i>0} w(i),\qquad
 w(i)=\tfrac12\operatorname{popcount}(i\mathbin{\mathrm{XOR}}2i).
$$
The [Nim weight](NIM-TURN-MISMATCH.md) counts binary runs of ones. Here an even positive payment counts and a turn beside zero contributes nothing. These are actual integer costs on each path, distinct from the interpolation statistic that charges some turns.

Uniformly over all the indicated rows and selections, for sufficiently large $N$,

1. At most $W(\log N)^{-1/5}$ selected sites have $P\le \ell/4$.
2. At most $W\exp(-\ell\sqrt{\log\ell}/5)$ selected sites have $V\le \ell\sqrt{\log\ell}/6$.
3. For $1\le k=o(\ell)$ the number with $P\le k$ satisfies the stronger bound
   $$
                  W\exp\{-(C+o(1))\ell^2/(k+2)\}.                    \tag{1}
   $$
   For common terminal height $e$ replace $k+2$ by $k+1$. At fixed $k$ the error in the exponent is $O_k(\ell\log\ell)$.

For the $\{1,4\}\to\{0,3\}$ transition one can mark a run if **any** four on it has a cheap winner. Selecting one such four counts the whole run. Each run has at most two switches, so twice these bounds also limit switches with a cheap incoming four. The estimates can still exceed the total number of runs on a particular row. They give no lower bound for an individually specified winner.

## Count early payments while allowing any size

Stratify the paths by the number $j$ of positive payments through row $r$. The number of possible top sources with such a surviving path is at most
$$
                W\exp\{\ell-(C\ell^2-O(\ell\log\ell))/(j+2)+O(1)\}.        \tag{2}
$$
If we prescribe the height at row $r$, the denominator improves to $j+1$. Both statements are uniform for $0\le j\le r$.

First take $W=N$. The mechanism is the [source exception sieve](GILBREATH-SOURCE-EXCEPTIONS.md#a-superpolylogarithmically-small-exceptional-set) with a variable number of free readings. For $1\le E\le\exp(C\ell^2)$ discard roots $g_s>E$ at cost $O(NL/E)$ by telescoping consecutive gaps. For a remaining root each paid amount is at most $E$ because the path wins. Choose the $r$ directions, the $j$ paid positions, their amounts, and the source height. These choices cost at most $4^r E^{j+1}$. With prescribed height $h$ at the cut they cost at most $4^r E^j$, since $g_s=h+\sum_{i\le r}m_i$.

At step $i$ the newly exposed gap reaches the specified sibling by $i-1$ folds with the other inputs known. Reversing gives at most $2^{i-1}$ choices. It suffices even to ignore the winner inequalities during this count. If the previous gaps are at most $G$, the new gap is at most $E+(i-1)G$. Thus the $r+2$ prime offsets have diameter at most $2(r+1)(r+1)!\,E$ and its log is $O(\ell^2)$. Discard $O(\sqrt{NL}+r)$ possible seeds whose leftmost translated prime could be too small for the tuple sieve. For the remaining roots the log of their number relative to $N$ is at most
$$
 (j+1)\log E-r\ell+\tfrac12 r(r-1)\log2+O(\ell\log\ell)
   =(j+1)\log E-C\ell^2+O(\ell\log\ell).
$$
Indeed [tuple estimate (3)](GILBREATH-RARE-CUTS.md#counting-the-free-cuts) applies to each ordered gap word, with $X\asymp NL$. The prime anchor and direction choices locate the source. Let $K\ell\log\ell$ dominate the positive error in this estimate. Choose
$$
            \log E=(C\ell^2-K\ell\log\ell)/(j+2).                     \tag{3}
$$
Then the log relative count on the capped part is at most $-\log E$. The discarded large roots cost at most $\exp(\ell-\log E+O(1))$ in relative count. With prescribed height replace $j+1$ by $j$ in the word price and $j+2$ by $j+1$ in (3). This proves (2).

For the local version use the [same dyadic subdivision as for payment profiles](GILBREATH-ARITHMETIC-TURNS.md#count-the-bad-profiles). In a piece of physical length $Y$ contained in $[Q,2Q]$, $\sqrt N\le Q\ll NL$, $Y\ge Q^{17/30+\eta}$ for $0<\eta<\epsilon/2$, trim $r+1$ sites at both ends so the first $r$ steps stay inside. The tuple sieve now gives $\ll Y(C_\epsilon(r+2)\log\ell/L)^{r+2}$ translates per word, since $\log Y\asymp_\epsilon L$ and all translated primes exceed the sieve cutoff. Telescoping costs $O(Y/E)$ and the piece contains $\gg_\epsilon Y/L$ primes by the uniform prime window estimate. Hence the same relative bound holds. Splitting the source block into these pieces loses at most $O(\sqrt N+(NL)^{17/30+\eta}\log N+r\log N)$ sources from small initial primes, short pieces and trimming. This is power-saving relative to $W$ and fits (2). The later part of the path may leave the block.

## Use two different packings according to depth

Here is a common estimate for both costs. Suppose we count sites with at most $k$ positive payments in total and at most $J$ through row $r$, where $1\le k\le\ell^2$ and $0\le J\le\min(k,r)$. Put
$$
 D=\frac{C\ell^2}{J+2},\qquad B_k(t)=k\log\!\left(56(1+t/k)\right).
$$
When $J=k$ and the terminal height is prescribed we may use $D=C\ell^2/(k+1)$, since the stratum $j=k$ cannot pay further and its row-$r$ height is prescribed. All smaller strata already have denominator at most $k+1$.

For the count $R$ we claim
$$
 \log(R/W)\le -D+\ell+B_k(D)+O\left(\frac{D\log\ell}{\ell}+\log\ell\right).
                                                                    \tag{4}
$$
Only the case $R>0$ needs discussion. Write $t=\log(T+1)$ and use the notation $F_k(n),G_k(n)$ of [exit packing](GILBREATH-EXIT-PACKING.md). With $n\le t/\log 2+1$,
$$
 G_k(n)=1+7F_k(n)=\sum_{i=0}^k14^i\binom ni\le\exp(B_k(t)).
$$
Indeed if $n\le k$, use $15^n$. Otherwise use $14^k(\exp(1)n/k)^k$, bounding the binomial sum by evaluating $(1+z)^n$ at $z=k/n$. The constant $56$ exceeds $14\exp(1)/\log 2$.

**If $t\le D$**, use (2) and group by the position reached on row $r$. A fixed source has at most $r+1$ such positions. From each position at most $1+6F_k(\lceil\log_2(T-r+1)\rceil)$ selected descendants are possible. In the common-height case the current height gives a one-site core when larger than $e$. If it equals $e$, all future payments vanish and two descendants would have intersecting supports divisible by $e$, contradicting separation by the [route gcd identity](GILBREATH-ROUTE-GCD.md#exact-invariant-for-arbitrary-routes). For varying heights use the gcd-one version of packing. Sum over the $O(r+1)$ strata in (2), using that the weakest bound corresponds to the largest denominator. This proves (4) here.

**If $t>D$**, group directly by terminal position. All terminal sites lie in a strip of width at most $W+T$, since a path can move left by at most $T$ sites. Split into intervals of $2^n$ sites with $n=\lfloor\log_2(T+1)\rfloor$. The final $2^n-1$ steps contain at most $k$ payments on each selected path. The short-interval bound gives at most $6G_k(n)$ sites per piece, regardless of source. Hence
$$
                 \log(R/W)\le -\min(t,\log W)+B_k(t)+O(1).
$$
For $t\le\log W$, $-t+B_k(t)$ decreases in $t$. For $t>\log W$ the cost $B_k(t)=O(\ell^3)$ is negligible compared with $\log W\gg L$. This proves (4). Switching to the short-interval bound is essential here. Multiplying the exceptional source count by the worst multiplicity at $T=N-1$ would lose much of the saving.

## Consequences

For $k=o(\ell)$ take $J=k$. Then $\ell=o(D)$ and $B_k(D)=o(D)$, giving (1). For $k=\lfloor\ell/4\rfloor$ the coefficient of $\ell$ in the saving $D-\ell-B_k(D)$ tends to
$$
                    4C-1-\tfrac14\log(56(1+16C))>0.24 .
$$

For the weighted claim put $s=\ell\sqrt{\log\ell}$ and $\alpha=1/(5\log 2)$. Dates $1,\ldots,r$ fit in $d=\lceil\log_2(r+1)\rceil$ bits. A word with $a$ runs of ones has $2a$ boundary positions among the $d+1$ possible positions between padded digits. Thus the number of those dates with $w(i)<\alpha\log\ell$ is at most
$$
 \sum_{a<\alpha\log\ell}\binom{d+1}{2a}
      \le \ell^{H_2(2/5)+o(1)}
      =o(\ell/\sqrt{\log\ell}),
$$
where $H_2$ is binary entropy. Indeed $d=(\log\ell)/\log2+O(1)$, and one may bound the sum by evaluating $(1+z)^{d+1}$ at $z=2/3$. Thus for $V\le s/6$ we can take $k=\lfloor s/6\rfloor$ since every date has weight at least one, and
$$
 J=\left(\frac1{6\alpha}+o(1)\right)\frac{\ell}{\sqrt{\log\ell}},
$$
by allowing all exceptional early dates plus $\lfloor s/(6\alpha\log\ell)\rfloor$ ordinary ones. The coefficient of $s$ in $D-\ell-B_k(D)$ tends to
$$
                    6C\alpha-\tfrac16\log(56(1+36C\alpha))>0.22.
$$
Equation (4) now gives both explicit bounds.

**OPEN.** One surviving wall ancestor could belong to the exceptional set. To use these estimates on a particular failure one still needs to force enough separated representatives, or to localize the selected ancestor more sharply than the present uniform prime-window argument.
