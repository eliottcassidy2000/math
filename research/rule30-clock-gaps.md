# Longer gaps after a Rule 30 period doubling and bounds on both center colors

**PROVED with FINITE-EXACT graph and small-orbit checks.** For the
single black seed let a run of length \(L\) begin at age \(a\ge512\).
The run may be any monochromatic interval, including a proper part
of a longer run. With \(k=\lfloor\log_2 a\rfloor\), the center obeys
\[
\begin{array}{ll}
 \text{black} & 5L+72k+238\le3a,\\
 \text{white} & L+24k+85\le a .
\end{array}                                                     \tag{1}
\]
On the left edge, after the first loss of period \(2^e\), \(e\ge2\),
the next permanently white diagonal is at least **48** depths from
the permanently white diagonal that caused that loss.

These are restrictions on the single-seed history. A periodic word
with bounded runs can satisfy (1) at every sufficiently late age.
Nonperiodicity, limiting balance and the general computation lower
bound in the [Rule 30 prizes](https://rule30prize.org/) remain open.

## How the clock gaps are tested

Use black \(=1\) and
\[
 x_{t+1}(i)=x_t(i-1)\oplus(x_t(i)\lor x_t(i+1)),
 \qquad x_0(i)=[i=0].
\]
In left-edge coordinates \(D_i(t)=x_t(i-t)\) the first two columns
are one from time one onward, and
\[
 D_{i+2}(t+1)=D_i(t)\oplus(D_{i+1}(t)\lor D_{i+2}(t)).           \tag{2}
\]
A period may be a multiple of the least period. A column is called
white here if it is identically zero from some age onward.

Suppose \(D_i,D_{i+1}\) have period \(P\) from time \(h\).
If the second column is black at any time from \(h\) on, it is black
in the first \(P\) ticks there. The corresponding update in (2)
forgets \(D_{i+2}(t)\). Comparison with the same update one period
later gives equality of the outputs, propagated indefinitely by the
repeating inputs. Thus \(D_{i+2}\) has period \(P\) from \(h+P\).
Otherwise \(D_{i+1}\) vanishes from \(h\) onward and
\(D_{i+2}(t+P)\oplus D_{i+2}(t)\) is constant there, equal to the
XOR over one period of \(D_i\). This recovers the two cases of
[THM-4047, left-front affine monodromy](../01-canon/theorems/THM-4047-rule30-left-front-affine-monodromy-clock.md).

For \(P=2^e\), \(e\ge2\), write \(r+1\) for the first depth without
eventual period \(P\), when it exists. Then \(D_r\) is white and
\(D_{r+1}(t+P)=1-D_{r+1}(t)\) for every sufficiently late \(t\).
Suppose \(r+g\) is the next white depth. Since \(D_{r+1}\) has
period \(2P\) and all the intervening columns reset, the whole strip
from \(r\) to \(r+g\) has eventual period \(2P\). In particular
\(q=D_{r+g-1}\) has that period. We prove \(g\ge48\), strengthening
the gap 23 in the [prize kit's first-loss bounds](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30FirstLossBounds.lean).
The use of paired backward windows follows the kit. The larger
finite range below uses a test on strongly connected components.

Take the periodic tails and write \(F_i=D_{r+i}\) there. From
\(F_g=0,F_{g-1}=q\), reconstruct
\[
 F_{i-2}(t)=F_i(t+1)\oplus(F_{i-1}(t)\lor F_i(t)).
\]
Thus \(F_i(t)\) for \(i<g\) uses at most the samples
\(q(t),\ldots,q(t+\lfloor(g-1-i)/2\rfloor)\), by downward induction.
Take \(h=\lfloor(g-1)/2\rfloor\). Enumerate every binary word of
length \(h+1\), directed from its first \(h\) bits to its last \(h\)
bits. Keep an edge precisely if \(F_0(t)=0\), labeling it with
\(F_1(t)\). The strip gives a closed walk confined to one strongly
connected component \(C\).

Within each \(C\), form the graph on ordered pairs of vertices whose
two simultaneous edges have opposite labels. Comparing the walk with
its time translate by \(P\) gives a closed walk in this graph.
After \(P\) steps the two coordinates swap, by the \(2P\)-period
of \(q\). Hence a necessary condition is some pair edge
\(z\to z'\) such that \(z,z'\) and the swap of \(z\) are in the
same strongly connected component. The edge condition rules out
counting an isolated diagonal pair as a witness.

The [checker](../04-computation/experiments/eight_rule30_center_gaps.py)
exhausts \(2\le g\le47\). Gap one cannot occur since the first
post-white column changes to its complement. The complete list of
original components passing the necessary test is

| gap | internal edges | vertices |
|---:|---:|---:|
|5|2|2|
|21|4|4|
|23|10|10|

Each is a simple cycle since every vertex has an outgoing edge
inside the component and the two counts coincide. All three lengths
divide \(5P\) for \(e\ge2\). Therefore the output label repeats
after \(5P\), whereas five applications of the complement relation
force the opposite label. This proves the gap bound. In particular
the component test alone does not exclude the ten-cycle.

## Usable pairs at increasing depths

For every integer \(c\ge4\) put
\[
 P=2^c,\qquad j=48c+254,\qquad H=(j+1)P .
\]
Then \(D_j,D_{j+1}\) have period \(P\) from \(H\). To see this,
the checker finds equal depth-0-through-399 prefixes at ages 3200
and 3208. The recurrence of this finite prefix is autonomous, so its
period is eight from age 3200. Thus the white depth immediately
before the first loss of period eight is at least 399. For successive
losses the preceding white depths increase by at least 48. Indeed
each next loss requires another white column, because at the former
loss the period only doubles. If a loss does not exist, all later
periods under consideration already hold. It follows that all
depths through \(399+48(c-3)=j+1\) have eventual period \(P\).

For the stated onset, start with depths zero and one from age one.
Each reset costs at most \(P\) ticks. In the white case the constant
XOR over one period must vanish by eventual \(P\)-periodicity, so
no waiting is needed. Thus \(1+jP\le H\) suffices.

For the next two arguments assume
\[
                              a\ge64P^2.                         \tag{3}
\]
Since \(j+1=48c+255\le28P\) for \(c\ge4\), verified at four and
preserved by incrementing \(c\), we have
\[
 H+4P^2\le32P^2\le a/2,\qquad a\ge j+9P+2.
\]
Consequently if each depth in \([j+1,J]\), \(J\le j+4P\), has
at least one black sample at an age \(\ge a/2\), repeated resets
give the pair at \(J,J+1\) period \(P\) from \(H+(J-j)P\).
This needs only one black sample at each depth. Their times may vary.

Neither the checkerboard \(E_i(t)=[i-t\text{ even}]\) nor its complement
can agree with that pair for \(P\) consecutive ticks at ages
\(\ge a/2\). Since \(P\) is even, such agreement would persist
forever. Solving (2) to the west would force \(D_0\) to alternate.

## White intervals

Suppose the center is white for \(L\) ticks from \(a\). We prove
\[
                              L\le a-j+1.                       \tag{4}
\]
Assume \(L\ge a-j+2\). Let \(v+1\) be the first positive black
position at time \(a\), which exists since the rightmost black cell
is at \(a\). Set \(d=a-v-2\). The center's eastern neighbor stays
white for the first \(v\) ticks of the window and is black thereafter
within the window. Before arrival the first eastern black moves left
one position per step, and after arrival the zero center makes its
neighbor monotone. Therefore for \(0\le m<L\)
\[
             x_a(-m)=[m>v]\,[m\text{ odd or }m=v+1].             \tag{5}
\]
For a verification let \(R(m,v)\) denote the right side. At time
\(a+t\) use \(v' = \max(0,v-t)\) and \(m+t<L\). The claims for
\(m=0,1\) follow from the center and its neighbor. For \(m\ge1\)
the leftward inverse update reduces to
\[
 R(m+1,v')=R(m,\max(0,v'-1))\oplus(R(m,v')\lor R(m-1,v')).
\]
The cases \(m<v',m=v',m>v'\) give respectively zero, one and
the indicator of even \(m\).

In depth coordinates (5) gives a checkerboard at age \(a\) on
\([j-1,d]\) when this interval is nonempty. A checkerboard on
\([u,v']\) persists after \(s\) steps on \([u+2s,v']\) by (2).
Hence every depth in \([j+1,d]\) is black at \(a\) or \(a+1\).

* If \(d\ge j+2P\), apply resets through \(J=j+2P-1\).
  The pair at \(J,J+1\) stays on the checkerboard through the first
  \(P\) ticks from \(a\), which is impossible.
* If \(d<j+2P\), put \(n=\min(v,L-1)\). The physical row at \(a\)
  is white on \([-n,v]\) with a black cell immediately to its right.
  At some earlier time \(s\) with \(2s\ge a+v-1\), all depths
  \([a-n-2,a+v-2]\) are black. To show this, read a white interval
  \([u,w]\) backwards. In the preceding row the bits on
  \([u-1,w-1]\) are constant, equal to the OR of the previous
  bits at \(w,w+1\), by solving the update from right to left.
  If that OR is zero, the white interval enlarges to
  \([u-1,w+1]\) with the black marker again immediately to its right.
  This cannot continue to age zero. After \(m\) enlargements the
  marker at \(v+m+1\) is no farther right than age \(a-m\).
  Thus the final black predecessor at \(s=a-m-1\) has
  \(2s\ge a+v-1\), and its black interval in depth coordinates
  starts at \(a-n-2-2m\) and ends at \(a+v-2\), as required.

  In the second case \(v\ge1\), so \(s\ge a/2\). The black interval
  starts no later than \(\max(d,j-3)\) because \(L\ge a-j+2\).
  It ends at least at \(j+4P\). Together with the checkerboard
  samples it gives every depth from \(j+1\) to \(j+4P\) a black
  sample. This gives period \(P\) at depth \(j+4P\) from at most
  \(a/2\). Yet the whole interval \([j+2P,j+4P]\) is black at
  \(s\). One tick later the subinterval obtained by deleting the
  first two sites is white. It stays white while deleting two sites
  per tick, so its last site is white at \(s+P\), a contradiction.

The key step in (4) is to use both the alternating and constant
parts of the starting row. The second part supplies resets missing
from the first. Compare the [white-run logarithmic margin](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30WhiteRunLogMargin.lean)
for the backward white-interval argument and the [starting-row formula](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30CenterRuns.lean).

## Black intervals

We adapt the [staggered checkerboard argument](rule30-black-log.md).
A black run of length \(L\) makes the physical interval
\([-L+1,0]\) a checkerboard at age \(a\), with black on even sites.
Indeed the western neighbor must be zero for the first \(L-1\)
ticks and inversion continues the alternation westward, shortening
the horizon by one each time.

A checkerboard on physical sites \([u,v]\) forces one with the same
phase on \([u-1,v-4]\) one tick earlier. For completeness, given the
two unknown old bits at \(v,v+1\), reconstruct the bits to their
left by XOR of the displayed checkerboard bit with the OR of the two
old bits to its right. For the four choices of the unknown pair,
the possible offsets \(r\ge1\) where the old bit at \(v-r\) differs
from the checkerboard are given below, up to the available width.

| checkerboard at \(v\) | 00 | 01 | 10 | 11 |
|---|---|---|---|---|
|0|1,2|none|none|none|
|1|1|2,3|none|none|

Here the pair is ordered \(v,v+1\). Four and five steps of the
inverse rule give two correct consecutive bits, which continue
without error. This is [black-run erosion](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30BlackRunErosion.lean).

At age \(a-s\) the checkerboard therefore covers depths
\([a-L+1-2s,a-5s]\). Suppose \(5L+3j\ge3a+21\). For each
\(j\le i\le j+4P\) the pair at depths \(i,i+1\) is covered when
\[
 \max\left(0,\left\lceil\frac{a-L+1-i}{2}\right\rceil\right)
 \le s\le\left\lfloor\frac{a-i-1}{5}\right\rfloor .
\]
Before imposing the zero lower bound, the count is at least
\((5L-3a+3i-10)/10\ge(11+3(i-j))/10\). Thus there are at least
two consecutive times for every pair, and at least \(P\) for the
last pair. If clipping at zero is necessary, at least \(P\) times
remain by (3). All these ages are at least \(4a/5\). Resets now
give period \(P\) at the last pair, contrary to a full checkerboard
period there. We have proved
\[
                              5L+3j\le 3a+20.                   \tag{6}
\]

## Translation and reproduction

For \(a\ge16384\), take \(c=\lfloor(k-6)/2\rfloor\).
Then \(c\ge4\), (3) holds and \(j\ge24k+86\). Equations (4) and
(6) give (1). For \(512\le a<16384\) the checker evolves the actual
seed through age 16499 and verifies that every run in question ends
inside the sample. The minimum slacks in (1) are 210 for white and
648 for black.

    python3 04-computation/experiments/eight_rule30_center_gaps.py
    python3 -O 04-computation/experiments/eight_rule30_center_gaps.py

The checker uses NumPy and SciPy. Its packed backward update uses
low bits for early times and is compared with direct list recurrence
on all windows through gap 15 and selected windows for every larger
gap. The seed update is checked against signed-site evolution for
128 ticks. The graph test checks all windows at every stated gap.
This is a finite integer computation, without a Lean formalization.
