# What a quiet Rule 30 center costs at every spatial resolution

**PROVED.** Use a single live cell at zero and write
$$
 a_{t+1}(x)=a_t(x-1)\oplus(a_t(x)\vee a_t(x+1)),\qquad
 D_t(x)=a_t(x)\oplus a_{t+p}(x),\quad p\ge1.
$$
Logs are binary. If the center eventually repeats with period $p$, then
$$
 \boxed{\displaystyle
 \frac1N\sum_{t<N}\sum_{x=1}^{N}D_t(x)
       \ \gg\ 2^{\sqrt{2\log N}}.}                                      \tag{1}
$$
In fact take any integer width $w=w(N)\to\infty$ with $w\le N/4$. There is a window of $w$ consecutive dates ending between $N/3$ and $N-1$ in which the **mean number of disagreements within the first $w$ positive sites** is $\gg 2^{\sqrt{2\log w}}$. The same terminal date works for all those widths.

This holds for every fixed lag, even if periodic moving interfaces exist. [Earlier strip estimates](RULE30-RETURN8.md) controlled a peak. Compare [Molina et al., R30-20261215-bc433f](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261215-bc433f) for the moving-frame disagreement game and [The Impact of Reversibility on Parallel Pebbling, Theorem 1](https://opencryptology.org/2024/334/versions/20260428T172000Z.pdf#page=12) for the line cost and prefix split. We supply the proof here. The key conversion uses **a different clock on each pair of addresses**. A supporting mark can disappear in the tick that uses it. The new clock keeps the support through the move at a cost of at most two in area.

**OPEN.** Large eastern disagreement is consistent with current knowledge of the seed. This is a necessary condition for periodicity. It leaves [Problem 1](https://rule30prize.org/) open. Pebbling cost here counts cells in a physical diagram and implies no machine lower bound.

## A finite theorem with a clock and a ruler

Let $H=nd$ for integers $d\ge1$, $n\ge2$. Assume just
$$
        D_{T+i}(0)=0\quad(0\le i<H),\qquad D_{T+H}(1)=1.             \tag{2}
$$
This part works for two arbitrary Rule 30 solutions in place of the time translates. At date $i$ mark sites $1\le x\le i$ having $D_{T+i}(x)=1$. Group them by address $k=1+i-x$. Bin $j$ consists of $2d(j-1)<k\le 2dj$. Write $b_i$ for the number of occupied bins. Put $m=\lfloor n/2\rfloor$. For **each** $r=0,\ldots,d-1$,
$$
     2\sum_{j=1}^n b_{jd-r}\ \ge\ F(m)\ \ge\ \frac{m}{16}\,2^{\sqrt{2\log m}}.       \tag{3}
$$
Here $F$ is the line cost below. Summing over $r$ retains the factor $d$. Taking every other occupied bin gives actual sites at mutual distance at least $2d+1$. A cluster inside one bin earns just one count.

**Nim and the missing information.** Place a one-bit Nim heap at each of the two time reads. Their XOR is the disagreement. In the moving frame the old bit at $k$ is XORed with the OR of the two old bits at $k-1,k-2$. Toggling a disagreement at $k>2$ requires an old disagreement at one of those smaller addresses. The new address $i+1$ has an agreeing old center by (2). Extend the triangle by zeros at $k>i$ and allow the first two addresses to change freely. This keeps a necessary move rule only. A differing input can be masked by a common one in the other OR input. XORing an entire bin would also lose two simultaneous disagreements, so we keep its nonemptiness.

In at most $d$ ticks a toggle at $k>2d$ requires some old mark in $[k-2d,k-1]$. Indeed agreement on this interval leaves the two predecessors agreeing at each of the ticks, by finite propagation. Therefore a bin can change occupancy only if the preceding bin was occupied at the start, with the first bin free. For a death apply the toggle test to the **least** old marked address in the bin. For a birth the whole bin was empty. Also the rightmost marked address can advance at most two per tick, with initial maximum zero. The terminal mark at $k=H$ forces a mark at least $H-2r$ at date $H-r$. Sample dates $0,d-r,2d-r,\ldots,nd-r$. The final sample reaches at least bin $m$. Every intervening bin must have been visited, by the preceding-bin rule.

## A reversible clock

Write $P_i(j)$ for sampled occupancy, with $P_0$ empty. Stop at a sample $l$ with bin $m$ occupied. Restrict to the first $m$ bins and read them at integer clock dates
$$
        Q_s(j)=P_{\lfloor(s+j)/2\rfloor}(j),\qquad 0\le s\le 2l-m.
$$
Since $P_i(j)=0$ for $i<j$, the new start is empty. The end has bin $m$. A change at $j>1$ from sample $i$ to $i+1$ happens across $s=2i+1-j$ to $s+1$. **Both** readings of $j-1$ there are from sample $i$. Hence every toggle has an occupied predecessor before and after it. Each original occupied bin contributes at most twice. There is no extra factor for serializing a long simultaneous deletion.

## A finite cost bound

Let $F(n)$ be the least area of any such reversible parallel line play on $1,\ldots,n$ from empty to occupying $n$, freeing site one. Count each row by its number of occupied sites, with half weights on the two endpoint rows. This makes costs additive under cutting at a row and invariant under reversal. A visit to $n$ needs visits to every earlier site, so $F(n)\ge n-1/2$. For $1\le k<n$,
$$
 F(n)\ \ge\ F(n-k)+F(k)+\min\{F(k),n-k\}.                           \tag{4}
$$
Project onto the suffix, freeing its first site. It pays at least $F(n-k)$. The prefix pays $F(k)$ through the first visit to $k$. If the prefix later empties, the reverse trip pays another $F(k)$. Otherwise it remains occupied over at least $n-k$ further ticks. The suffix was still empty at that first visit. These charges use disjoint sites or disjoint time intervals, with shared endpoint halves.

Here is an explicit induction avoiding any exponent loss. Write $s=\sqrt{2\log n}$, $h(n)=2^s$, $f(n)=n h(n)/16$. For $2\le n\le256$, $F(n)\ge n$ since at the first visit to $n$ its predecessor also persists into that row. The case $n=1$ is immediate. For $n>256$ take $k=\lceil6n/h(n)\rceil$. Then $k\le 7n/h(n)\le 7n/16$, and $f(k)\le7n/16\le n-k$. Moreover
$$
 2\log k\ \ge\ (s-1)^2+2\log 6-1\ \ge\ (s-1+3/(2s))^2,
$$
since $s\ge4$. Thus $2h(k)/h(n)\ge2^{3/(2s)}\ge1+1/s$. On $[n-k,n]$ the derivative $f'(x)=h(x)(1+1/\sqrt{2\log x})/16$ is increasing (differentiate in $\sqrt{2\log x}$). Hence
$$
             f(n)-f(n-k)\le k f'(n)\le 2 f(k).
$$
Induction in (4) gives $F(n)\ge f(n)$. The reversible clock proves (3).

## Getting the window from the physical seed

As in the [inverse decoder](RULE30-RETURN8.md), if the center agrees on $[u,2u+p]$, there is a date $t$ in that interval with $a_t(0)=0$ and $D_t(1)=1$. Otherwise the two OR terms at the center agree too. The identity
$a_v(x-1)=a_{v+1}(x)\oplus(a_v(x)\vee a_v(x+1))$
then propagates agreement one site west per date spent, giving $D_u(-u-p)=0$. That site is live at time $u+p$ and outside the light cone at $u$.

Take $u=\lceil N/3\rceil$. For all sufficiently large $N$, $2u+p<N$ and the periodic tail includes $[u-\lfloor N/4\rfloor,2u+p]$. For each $2\le H\le N/4$ apply (3) with $T=t-H$ and $d=1$. The triangle lies within $1\le x\le H$ on dates $t-H+1,\ldots,t$. This gives the simultaneous window claim and, taking $H=\lfloor N/4\rfloor$, (1). Replacing $N$ inside $h$ by a fixed positive fraction changes its value by a factor tending to one.

**A finite alternative without an asymptotic assumption.** For any $u\ge H$ either a center lag mismatch occurs in $[u-H,2u+p]$, or a common terminal date in $[u,2u+p]$ passes (3) at every scale $nd\le H$. In particular, failure of even one of the ruler tests at **each** candidate date forces a real center mismatch. This is where an upper estimate would have to enter.

**FINITE-EXACT.** Run `python3 -B rule30_nim_area.py` here. The [checker](rule30_nim_area.py) finds minimum costs by shortest paths on all binary states for each length 1 through 12. At length 12, minimum full old-row area is 28, minimum reversible trapezoid area is $79/2$, and recursion (4) with the elementary bases gives 28. It also checks all 23,806 admissible lag, terminal date, stride and sample-count choices with $1\le p\le64$, terminal date below 2,048 and (2) for the seed. The largest tested $H$ is 14. These tests illustrate the conversion. The proof does not extrapolate them.

