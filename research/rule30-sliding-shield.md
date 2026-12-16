# Period bounds from a moving eastern strip in Rule 30

**PROVED with a FINITE-EXACT certificate.** Suppose the single-seed
center eventually has period \(p>0\), with \(k\) white phases in
that period. The period need not be least and the transient is arbitrary.
Then
\[
 \boxed{p\le F(k)},\qquad
 (F(0),\ldots,F(6))=(0,9,23,48,106,202,350).
\]
For \(k\ge6\) use
\[
 F(k+1)=F(k)+B(1+\lfloor F(k)/4\rfloor),\qquad
 B(j)=\min\left(7j+2,\left\lfloor\frac{13j+10}{2}\right\rfloor\right).
\]
In particular \(F(k)=O((21/8)^k)\). A cyclic black run of length
\(r<p\) must satisfy
\[
 r<B\left(\left\lceil\frac{p-r}{4}\right\rceil\right),
 \qquad 21r<13p+75 .                                             \tag{1}
\]
Thus for instance a 1000-tick clock containing 625 consecutive black
ticks is impossible. All these bounds hold at **any fixed site of
any initial row with a leftmost black cell**.

[Problem 1](https://www.rule30prize.org/) remains **OPEN**. Even the
two-tick alternating word passes these necessary tests. No finite
survivor is asserted to occur. The prefix argument also gives a finite
obstruction without a periodicity hypothesis, stated below.

## What changes relative to the earlier bounds

The [seven-tick relay](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261122-a963b5)
and [white-span recursion](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261130-5a1e53)
give the comparison column in the following table. The latter starts
at zero and adds \(9+7\lfloor F/4\rfloor\), with exponential base
\(11/4\). We use two changes. Retaining the unsettled part of the
eastern strip across successive pairs lowers the asymptotic slope.
Reading the exact subsequent driver gives a separate gain in the
first six bounds.

| White phases | Earlier span recursion | Here |
|---:|---:|---:|
| 1 | 9 | 9 |
| 2 | 32 | 23 |
| 3 | 97 | 48 |
| 4 | 274 | 106 |
| 5 | 759 | 202 |
| 6 | 2091 | 350 |

The comparison is between these particular criteria. Other tests can
exclude individual shorter clocks. See also the
[kit relay](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30PulseRelay.lean),
[overlapping protection](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261027-317c64),
and the repository's
[adaptive 25-cell block](../05-knowledge/results/ramanujan_rule30_adaptive_strip_front_sharp_35_over_8_20261211.md).
That block gives \(35/8\) ticks per cell for a fixed strip problem.
Below the window slides after every captured pair on an infinite
right half. The new cells are always present there. Applying the same
method at the end of a finite strip would need a separate end argument.

## Locating a disagreement

Translate the observed site to zero. With black equal to one, write
\[
 x_{t+1}(i)=x_t(i-1)\oplus(x_t(i)\lor x_t(i+1)),\quad
 c_t=x_t(0),\quad e_t=x_t(1).
\]
If \(c\) has period \(p\) eventually, there must be arbitrarily late
white dates \(u\) with \(e_u\ne e_{u+p}\). Otherwise
\(x_t(-1)=c_{t+1}\oplus(c_t\lor e_t)\) would have period \(p\)
from some time \(T\) along with the center. Inversion would give
period \(p\) from this same time at every site to the west, by
induction. But the leftmost black position moves left one site
per tick. For \(T\) sufficiently large its position at time \(T+p\)
is west of the center and white at \(T\), a contradiction. This is
the masked form of Jen's argument. In particular \(k>0\).

Compare the histories starting one period apart at such late dates.
Their drivers \(c\) coincide. We now ask how far back the successive
white dates can be from a disagreement at site one.

## A moving 22-cell calculation

First force a black driver forever, with arbitrary initial right half.
The initial pair \(01\) of the right half, if present, stays fixed
regardless of its right neighbor, and the next pair sees a black
driver. Let \(T_j\) be the first time the prefix is \((01)^j\).
We claim
\[
             T_j\le\min(9j,\lfloor(17j+6)/2\rfloor).             \tag{2}
\]
For the first bound, all \(2^{11}\) initial words settle the first
pair within nine ticks. More distant bits are outside the light cone.
Restart after each pair. The single-pair deadline really is nine,
but successive worst cases need not be compatible.

For the second bound store the first 22 unremoved cells, nearest
in the low bit of a nonnegative integer \(x\). Use these edges.

* If \(x\bmod4=2\), drop two cells in zero time. The successors
  are \(\lfloor x/4\rfloor+b2^{20}\), \(0\le b<4\), with weight
  \(-17\).
* Otherwise take a tick of weight \(2\). Allow either next eastern
  input \(b\in\{0,1\}\). The successor is
  \[
   ( (2x+1)\ {\rm XOR}\ (x\ {\rm OR}\ \lfloor x/2\rfloor\
                         {\rm OR}\ b2^{21}))\bmod 2^{22}.
  \]

Every true run lifts to these edges, including immediate successive
drops. Blind choices at the right edge can admit additional paths.
The [checker](../04-computation/experiments/eight_rule30_sliding.cpp)
constructs integers \(-17\le h(x)\le6\) with
\(h(x)\ge w(x,y)+h(y)\) on **every** edge. It starts at \(-17\),
sweeps in increasing order raising values to meet the inequalities,
and separately checks all 10,485,760 edges with scalar cell updates.
Stopping is permitted immediately after a drop, so the last edge
alone uses \(h(x)\ge-17\). Telescoping through the \(j\)-th drop
gives \(2T_j-17j\le6\). There is a closed walk with 51 ticks and
six drops, showing the limiting coefficient \(17/2\) is sharp for
this graph. Such a walk may fail to lift to an infinite Rule 30 row.

## From an artificial wall to actual finite runs

Consider two arbitrary eastern histories with identical drivers
from tick zero, beginning with \(r\ge B(j)\) ones. Set \(w=2j\).
We claim they agree at site one at times
\[
                          r,\ldots,r+2w-1.                      \tag{3}
\]
It suffices to share the input through the tick before any queried
date. A common continuation can always be attached.

For each history separately replace the driver by permanent black.
For \(1\le i\le j\), monotonicity of \(B\) and (2) give
\(T_i\le B(i)+2i-2\le r+2i-2\). Thus for every \(1\le l\le w\)
the artificial trajectory has the alternating bit at site \(l\)
at both times \(r+l-1,r+l\). In particular this argument does
**not** require a settled \(w\)-site prefix at time \(r\).

Use as reference an entire alternating right half at time \(r\),
then drive it by the common actual inputs. At time \(r+l-1\)
the actual bit at \(l\) is still the artificial one by causality.
At \(r+l\) the only arriving change from the driver is the XOR
with \(c_r\oplus1\). This follows along the unique fastest path
since each update is permutive in its left input. Thus both dates
match the reference. Induction on \(s=1,\ldots,w\) gives agreement
with the reference throughout sites \(1,\ldots,s\) at \(r+s\).
Indeed site \(s\) uses the just-proved leading equality, and the
interior updates need at most site \(s\) at time \(r+s-1\), also
covered. Site one at \(r\) was already covered. At \(r+w\) the
full prefix is common. Losing at most one site per tick proves (3).

If the last \(r\) black ticks of a run are followed by white, the
next \(p-r\) ticks include representatives of every white phase.
Taking \(j=\lceil(p-r)/4\rceil\) would cover them all if \(r\ge B(j)\).
This contradicts the necessary disagreement and proves the first
part of (1). If \(21r\ge13p+75\), then
\(8r\ge13(p-r+3)+36\ge52j+36\), so
\(r\ge\lfloor(13j+10)/2\rfloor\), also impossible.

## A finite bound on the preceding white dates

More generally, take two histories with a common driver on a finite
interval. Suppose at a white date \(u\) their first eastern cells
disagree. If \(u_i\) is the \(i\)-th preceding white date in this
interval, then \(d_i=u-u_i\le F(i)\). Here \(u_0=u\). Indeed a run
of \(r\) black ticks just before \(u_i\) must satisfy
\[
                   r<B(1+\lfloor d_i/4\rfloor)
\]
by (3). Hence \(d_{i+1}=d_i+1+r\) obeys the stated recursion after
the initial six bounds, by monotonicity. In the periodic application,
take \(u\) sufficiently late that \(u-p\) is already in the periodic
tail, and \(u_k=u-p\). The recursion has growth at most \(21/8\)
per step plus a bounded additive term, giving the asserted big-O.

Here are the details of the first six bounds. They use the subsequent
bits of the driver in two ways. Store a suffix \(s\) listing the bits
strictly **after** \(u_i\) through \(u\), including the final zero,
so its length is \(d_i\). The drive to test, from \(u_i\) up to but
excluding \(u\), is the empty word at depth zero and otherwise
\(v(s)=0s[:-1]\). Adding a gap of \(r+1\) makes \(s'=1^r0s\)
and \(v(s')=01^r v(s)\).

1. For each \(j=1,2,\ldots\), ask whether a run of \(B(j)\) black
   ticks ending just before \(u_i\) would force agreement at \(u\).
   Start the reference stripe with \(w=2j\) sites and feed \(v(s)\).
   Through tick \(w\) keep the full reference prefix. The last site
   stays black until the input can reach it, so the outgoing update
   does not depend on the next site. From tick \(w\) on, the actual
   prefixes are common by the triangle proof. Retain the last site
   on an update when its old bit is black, and otherwise shorten by
   one. Any nonempty final prefix forces agreement. Stop at the first
   successful \(j\), which exists by \(1+\lfloor d_i/4\rfloor\)
   from (3). All \(r\ge B(j)\) are now impossible. This needs no
   monotonicity of the simulator's success in \(j\).
2. For the remaining \(0\le r<B(j)\), run a backward test on the
   first 12 eastern bits, allowing an arbitrary thirteenth bit at
   each tick. For each initial strip \(x\) record the set of possible
   first bits after the word. For the empty word this is the singleton
   containing the low bit of \(x\). To prepend a bit \(c\), take the
   union of the old sets at the two possible successors of \(x\)
   under \(c\). For \(v(s')\) do \(r\) black prepends followed by
   one white prepend to the table for \(v(s)\). If the union over
   initial strips is a singleton, discard this gap. If the table
   already forces a common bit before the white prepend, all longer
   gaps are discarded too. Otherwise only this particular gap is
   tested by the white prepend.

Both tests only remove impossible histories. In particular, failure
to determine a bit in a finite strip is never used to prove that an
actual disagreement is possible. Starting with the empty suffix, the
calculation visits the following nodes. At depth five only, skip the
children if \(d_i+B(j)\) cannot improve the largest depth-six span
already visited. Thus the final count depends on traversal order.

| Depth | Visited | Maximum distance | One maximizing gap list, earliest first |
|---:|---:|---:|:---|
| 1 | 9 | 9 | 9 |
| 2 | 89 | 23 | 16, 7 |
| 3 | 1,430 | 48 | 30, 11, 7 |
| 4 | 38,197 | 106 | 63, 25, 11, 7 |
| 5 | 1,928,324 | 202 | 96, 63, 25, 11, 7 |
| 6 | 31,375 | 350 | 148, 96, 63, 25, 11, 7 |

## Reproduction and remaining obstruction

With GCC or Clang supporting unsigned 128-bit integers, run

    d=$(mktemp -d)
    c++ -O3 -std=c++17 -Wall -Wextra 04-computation/experiments/eight_rule30_sliding.cpp -o "$d/slide"
    "$d/slide"

The solver and independent edge verifier are in the same file.
Controls check that eight black ticks still allow both first bits,
nine force the pair, the backward strip gives exactly the direct
cone answers through eight ticks, and the packed prefix computation
matches a list implementation through suffix length twelve. Normal
and undefined-behavior-sanitized builds give identical results.
This is a human argument with finite computations, without a Lean
formalization.

The largest surviving lists approximately double in reverse order.
The proof uses deterministic loss of information at black pairs and
the speed of the causal cone. No independence or stochastic drift
assumption on the gaps is available. Even when the period is small,
its eastern neighbor can remain complicated. For complementary
constraints see [the two phases at an alternating driver](rule30-hidden-phase.md),
[the required factor growth of the visible phases](rule30-clock-gaps.md),
and [the area required for eastern discrepancies](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-AREA.md).
The missing step is to exclude disagreement histories compatible with
the actual seed when the black intervals are too short to force
agreement. The finite strip intentionally discards that seed information.

## A test using only finite center words

**PROVED.** If a common driver word of length \(n\) ends in white
and has \(k\) whites including that last tick, a disagreement at site
one on that tick requires
\[
                              n\le F(k).                         \tag{4}
\]
There is no assumption on the tick before the word starts. Write
the word as \(1^r0s\). The suffix \(s\) is a node at depth \(k-1\).
The preceding search already requires \(r<B(j)\). For the final
backward step only, test the table for \(1^r v(s)\) before prepending
another white. This is the table called black in the loop. Its union
still contains both bits at the start of every iteration. Recording
\(|s|+r+1\) here gives maxima \(9,23,48,106,202,350\) again, checked
separately from the maxima after the additional white. The depth-five
pruning remains safe because the largest recorded closed gap is at
most the largest open value. For \(k>6\) use \(|s|\le F(k-1)\)
by the preceding white-date bound and \(j\le1+\lfloor |s|/4\rfloor\).

Consequently, for a repeated center word with period \(p>F(k)\)
and \(k\) whites per period, the visible neighbor is determined after
at most \(F(k)\) ticks, even on a finite occurrence. At a white tick
take the suffix of length \(F(k)+1\), which has at most \(k\) whites
since it fits in one period. At a black tick the visible bit is zero.
This proves the time bound by (4), including the trivial all-black case.

Specifically let the center agree at lag \(p\) on
\([a,a+L)\), with \(k\) whites among the first \(p\) ticks from
\(a\) and \(p>F(k)\). Put \(J(p)=24\lfloor\log_2p\rfloor+86\)
for \(p\ge16384\) and zero otherwise. For the actual singleton,
\[
                       L+J(p)\le a+p+2F(k).                     \tag{5}
\]
Indeed the two observations \(W_t=(c_t,(1-c_t)e_t)\) agree at
that lag for \(L-F(k)\) ticks starting at \(a+F(k)\). Apply
[the repeated-window inequality (8)](rule30-clock-gaps.md)
to the later start \(a+p+F(k)\). If \(L\le F(k)\) the result
follows directly from \(J(p)\le p\).

For any word whose visible bits are determined **from the outset**
by the common driver, the same argument drops \(2F(k)\) altogether,
without the white-count condition. This applies in particular to
the [forced loops on eight eastern sites](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-RESETS.md).
For such words the singleton cannot exhibit two consecutive copies
at a start \(a<J(p)\).

## What low complexity of the center would require

Let \(p_c(n)\) count the center's length-\(n\) factors over all ages.
At least one of the following holds for the singleton.

1. \(p_c(n)\ge n+24\lfloor\log_2 n\rfloor-O(1)\).
2. There are two limits of time translates of the singleton, defined
   for all integer times and positions, with the **same entire center
   column** and different eastern bits at a white center date zero.
   In that common past, the \(i\)-th preceding white date exists and
   is at distance at most \(F(i)\) for every \(i\ge1\). The controlled
   strip tests must allow the disagreement at every width.

Indeed, if for some radius \(h\) and age \(T\ge h\) the visible bit
at every \(t\ge T\) is a function of the center word on
\([t-h,t+h]\), then \(p_W(n)\le T+p_c(n+2h)\).
[Bound (7)](rule30-clock-gaps.md) implies the first alternative.
Otherwise, for each \(h\) take two ages at least \(2h\) with identical
center windows of that radius and different visible bits. Translate
both dates to zero. A diagonal subsequence stabilizes every finite
space-time box, since the alphabet is finite. The update passes to
both limits and the disagreement persists. Each suffix ending at
zero obeys (4), so there must be infinitely many preceding white
dates. If the \(i\)-th is at distance \(d\), the word from just
after that date through zero has exactly \(i\) whites and length
\(d\), proving the claim. The controlled strips contain the actual
restrictions of the two limits. Both limits must occur as limits of arbitrarily late
singleton histories, a condition that arbitrary free eastern inputs
need not satisfy.

In particular, one way to prove Problem 1 would be to show that the
visible bit is unique on each fiber of the center projection in this
limit set. For **eventual periodicity** specifically, the limiting
center in the second alternative would itself have to be periodic.
The existence of such ambiguous periodic fibers remains open.
