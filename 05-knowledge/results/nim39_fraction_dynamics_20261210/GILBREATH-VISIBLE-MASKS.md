# A fourth read before the last wall one, outside a sparse set of endpoints

**PROVED using [three-window deletion](GILBREATH-THREE-WINDOWS.md) and its prime-sign inputs.** Fix $0<\alpha<1$, let $D$ be the least dyadic integer at least $n^\alpha$, and write $w(m)$ for the number of binary one-runs. Use consecutive odd prime half-gaps, starting at 3. For **every** $n\ge1$ put
$$
 s=\max\{t<n: A(t,0)\text{ is odd}\},\qquad u=n-s,\qquad X=A(s,u).
$$
Consider any path back to the top from $X$, with the next direction $d_{s+1}=0$. Use the [active read](GILBREATH-THREE-WINDOWS.md) $a_j=p_j\oplus((d_j\oplus d_{j+1})h_j)$, where $p_j$ is the skipped parent's parity and $h_j$ the current parity.

For fixed $K$, call $n$ exceptional if **some** such path and some three intervals of at most $D$ dates each, with union $E$, have
$$
       \sum_{1\le j\le s,\ j\notin E,\ a_j=1} w(\lfloor j/D\rfloor)\le K.        \tag{1}
$$
The difference from three-window deletion is that **the final read at $s+1$ has already been removed for free**. No safety, height or winner hypothesis enters the definition.

* Along exceptional $n\to\infty$ we necessarily have
$$
 s+1=n^{1-o(1)},\qquad u=n^{1-o(1)},\qquad
                 (s+1)\mathbin{\&}(u-1)\le n^{\alpha+o(1)}.            \tag{2}
$$
  Also $s+1$ has unboundedly many set bits in **each** fixed band $[n^a,n^b]$, $\alpha<a<b<1$. In fact the number of one-runs meeting that band tends to infinity.
* For every fixed $\alpha<\theta\le1$, every arithmetic progression of $\lfloor N^\theta\rfloor$ dates in $[N,2N]$ contains $o(N^\theta)$ exceptional dates, uniformly.
* At a [first failure of height two from six](GILBREATH-THREE-WINDOWS.md#what-six-must-do-beside-zero), take $\alpha>2/3$. Every active date $D\le j\le s$ on the winner is an **unpaid turn at three**. A sequence with only three length-$D$ windows of such turns, or bounded remaining weight after those windows, must obey all the exceptional restrictions. In particular, a bound $u\le n^{1-\epsilon}$ or $(s+1)\mathbin{\&}(u-1)\ge n^{\alpha+\epsilon}$ for fixed $\epsilon>0$ forces the residual weight to diverge. Four dates at pairwise distances at least $D$ follow by greedy covering with $K=0$.

The density estimate concerns the path problem on **all** endpoints. A first failure could be exceptional.

## A collision of two one-bits hides all lower tests

Let $j\ge1$, $L\ge0$, $V=j+L$ and $P_j(x)=[x\mathbin{\&}j=j]$ using low binary digits even for negative $x$. For $0\le i\le V$,
$$
              P_j(V-i)=[i\le L]\,[j\mathbin{\&}(L-i)=0].
$$
Indeed $V-i$ must be at least $j$, and then Lucas requires carry-free addition of $j$ and $L-i$. If $j\mathbin{\&}L\ne0$, let $H$ be its highest set bit **by value**, and put
$$
      p=j\bmod H,\qquad y=L\bmod H,\qquad r=p+y+1.
$$
If there is no common bit put $p=r=0$. Then **the first rank where the mask is one is exactly $r$**. In the conflict case, $i\le y$ keeps the shared bit. For $y<i<r$, the low $H$-residue of $L-i$ exceeds $H-1-p$, the largest allowed value. At $i=r$ it equals $H-1-p$, the conflict clears and all higher bits already passed. In particular $r\le L$.

Write $M$ for $j-p$ with all bits of value greater than $L$ removed. Throughout $0\le i\le V$,
$$
        P_j(V-i)=[r\le i\le L]\,P_p(i-L-1)\,P_M(i-L-1).             \tag{3}
$$
This follows by complementing $L-i$ on the indicated interval. The lower factor has a dyadic period at most $2\max(1,r)$, however many runs $p$ contains. For example $j=L=2^{2m}+\sum_{k=0}^{m-1}4^k$ has $m+1$ runs, while $M=2^{2m}$. All the other runs are hidden before $r$ and periodic above it.

## What the endpoint is obliged to show

Extend the path from $X$ by adding gaps on the left to $W_n=A(n,0)$. For $s<j\le n$ the skipped parity is $A(j-1,n-j)\bmod2$. This is an XOR of wall readings at indices $j-1$ through $n-1$, with the first coefficient one, by iterating $A(t,i+1)\equiv A(t,i)+A(t+1,i)\pmod2$. The directions are straight, so the sole active read above $s$ is $j=s+1$. Its term in [delayed interpolation](GILBREATH-PATH-BLOCKS.md#a-deterministic-rank-bound) is
$$
                          P_{s+1}(n-i),\qquad L=u-1.
$$

Along (1) this one mask **cannot be periodic with dyadic period at most $n^a$ on any fixed rank band $[n^a,n^b]$**, $\alpha<a<b<1$, even on a subsequence. Otherwise the [window expansion](GILBREATH-THREE-WINDOWS.md#combine-a-window-before-splitting-its-digits) leaves just three masks plus boundedly many run tests and a low word. Inside a smaller fixed band avoid the finitely many run periods and boundary representatives as there. The [surviving arc exclusion](GILBREATH-SURVIVING-ARC.md) or [attained-edge rank theorem](GILBREATH-RANK-BANDS.md) gives the contradiction. If the endpoint has only boundedly many runs meeting a fixed internal band, the same argument absorbs every lower test into the period and avoids the bounded run boundaries there. All bits strictly above the band change on one common translated grid of spacing larger than its upper endpoint, so need at most one further cut. This proves the run assertion.

Thus $s+1$ has full exponent and $L$ must too, since above $L$ the mask is zero. Suppose the largest conflict $H$ exceeds $n^{\alpha+\epsilon}$ for some fixed $\epsilon>0$. Inside $(\alpha,\alpha+\epsilon)$ choose a fixed exponent subinterval with positive margins avoiding $r$ on the log scale, passing to a subsequence. Below $r$ the mask vanishes. On a band above $r$ and below $H$ with fixed exponent margins, the lower test in (3) has period smaller than the lower endpoint, and the remaining tests change on a common grid of spacing at least $H$. Avoid its possible single boundary on a still smaller fixed band. This again gives a forbidden periodic interval. Since $j\mathbin{\&}L<2H$ in the conflict case, (2) follows.

## Count forbidden digits along one run of the wall

Fix $\alpha<a<b<\theta<1$ and work in an interval of $\lfloor N^\theta\rfloor$ dates in $[N,2N]$. At all exceptional endpoints $u>N^\theta$ eventually. Hence there can be at most **one** value of $s$ for such endpoints in this interval. If a later endpoint had a new last odd reading it would be at or beyond the earlier endpoint, giving $u\le N^\theta$.

The fixed $s+1$ has $k\to\infty$ set bits of values between $N^a$ and $N^b$, uniformly whenever an exception exists, by using an internal subband. By (2) each of those positions must be zero in $u-1=n-s-1$. In a full dyadic period of length the least power of two strictly greater than $N^b$ the fraction is exactly $2^{-k}$. Consequently the count is at most
$$
                      2^{-k} N^\theta+2N^b=o(N^\theta).
$$
Partition into shorter power intervals for $\theta=1$, discarding one incomplete piece. The argument gives no rate for $k$.

In fact take a progression of $\lfloor N^\theta\rfloor$ dates with arbitrary positive step $d$. If the estimate fails, pass to a subsequence with the largest power of two dividing $d$ equal to $N^{\delta+o(1)}$, where $0\le\delta\le1-\theta$. Fix $\alpha<\theta'<\theta$ and split into groups of $\lfloor N^{\theta'}\rfloor$ consecutive progression entries. Their spans are $O(N^{1+\theta'-\theta})$, so again each group has at most one exceptional value of $s$. Now take
$$
                \max(\alpha,\delta)<a<b<\delta+\theta'.
$$
All $k$ forbidden bits lie above the fixed low digits. Modulo the least dyadic integer above $N^b$, the progression visits every residue with those low digits once in each period of $N^{b-\delta+o(1)}$ entries, since the odd part of $d$ is invertible. The same fraction $2^{-k}$ applies on full periods, and an incomplete period is negligible in each group. The last incomplete group is negligible in the whole progression. This includes steps that are powers of three without any conjecture about their digits.

## A stronger weight for all paths

The following refinement is **uniform**, including at exceptional endpoints. On any path to $W_n$ delete any three length-$D$ windows from dates $1,\ldots,n$ as in the original theorem. For each remaining active $j\ge D$ let $L=l_j$ be its leftmost gap index. Choose either list below, independently.

1. For each run of $j$ restricted to bits of value at least $D$, mark its dyadic period and its two boundary representatives in the first period, using argument $i-L-1$.
2. Mark $j,L,r$ from (3), then the same run data for $M$ restricted to bits at least $D$.

For example a run from bit $2^e$ through $2^f$ has period $Q=2^{f+1}$ and its boundaries are $L+1-2^e,L+1$ modulo $Q$. Ignore zero marks. In every fixed internal band $[n^a,n^b]$, the number of **distinct dyadic bins** $[2^h,2^{h+1})$ hit by the chosen marks there tends to infinity, uniformly over paths, windows and choices.

Indeed if this count were bounded, pass to a fixed smaller band with positive power margins from every mark. In choice 1 every low run has common dyadic period smaller than the band, and every high run is constant there. In choice 2 the original mask has short period if the band lies above $j$. If the band lies below $j$, use (3). The two endpoint cuts are constant, the factor of order $p$ is either immaterial or low periodic by the mark at $r$, and the other runs are handled as in choice 1. All these periods divide a single dyadic period below the band. The deleted windows cost three unrestricted masks plus boundedly many runs, giving the same exclusion as before. Thus even an unbounded number of turns cannot concentrate their relevant scales in boundedly many bins. The original weight bound follows by always choosing list 1.

**FINITE-EXACT.** Run the [checker](gilbreath_visible_masks.py) in this directory with

    python3 -B gilbreath_visible_masks.py

It checks the first rank and (3) for $1\le j\le127$, $0\le L\le127$, including 14,197 conflicts among 16,256 pairs and 2,088,896 rank tests, and the sole final read for all 32,766 binary words of length $n+1$ beginning with one for $1\le n\le14$.
