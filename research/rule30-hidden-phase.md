# Both phases of the eastern neighbor beside an alternating Rule 30 column

**PROVED with a FINITE-EXACT graph calculation.** Drive the right half
of Rule 30 from site zero by an alternating boundary, from either phase.
The right half at time zero is arbitrary, including infinite support.
Observe site one. For any two such histories with the same boundary,
compare any \(n\) consecutive pairs of readings, grouped by boundary phase.

* For pairs **black then white**, identical black-phase readings force
  at most **142** white-phase disagreements.
* For pairs **white then black**, identical white-phase readings force
  at most **3** black-phase disagreements. This bound is attained.

Consequently, for the full-line evolution of any row with a leftmost
black cell, if some column eventually alternates, **each** of the two
phase subsequences at its immediate eastern neighbor must be aperiodic
even after an arbitrary transient. The black phase is the one where
the neighbor is masked out of the column's update. This statement does
not exclude an alternating column. [Prize Problem 1](https://www.rule30prize.org/)
remains open here.

## A finite certificate for the infinite-half claim

The update is \(x'_j=x_{j-1}\oplus(x_j\lor x_{j+1})\).
Fix the first boundary bit \(b\in\{0,1\}\) of each pair. At width
\(k\), encode the first \(k\) cells of a right half as an integer \(x\),
site one least significant. Compute a set \(A_k(x)\) of possible next
prefixes by appending two arbitrary bits, updating the first \(k+1\)
cells with boundary \(b\), then the first \(k\) with boundary \(1-b\).
The true history always follows these edges. Independent choices of
extensions at different times may add spurious paths, which only makes
a universal bound harder.

Use ordered pairs of prefixes \((x,y)\) having equal low bits, and edges
to pairs in \(A_k(x)\times A_k(y)\) with the same constraint. For
\(k\ge2\), mark a vertex if exactly one of \(x,y\) has both low bits
zero. This is precisely disagreement of the two following site-one
readings, since each is \(b\) XOR the OR of those two bits.

The following recursion bounds the number of marked visits on **any
realized finite path**, counting multiplicity. Begin at width one with
the set \(P=\{(0,0),(1,1)\}\). For a parent set \(P\) at width \(k-1\)
form the induced graph on its four lifts per vertex at width \(k\).

1. Partition this graph into strongly connected components. A component
   with no marked vertex has weight zero. A marked singleton with no
   self-loop has weight one.
2. For each remaining component \(C\), compute its weight by applying
   this same procedure with parent \(C\) at the next width.
3. Return the largest sum of vertex weights on a path in the directed
   acyclic graph of components.

For correctness, a path spends at most one contiguous interval inside
each component and visits a loopless singleton at most once. A realized
interval spent inside \(C\) lifts to an interval of the same length with
exactly the same marked positions in its next-width graph. This follows
from the actual next cell of each right half at each time, without any
periodicity or recurrence assumption. Backward induction from the last
width proves the bound. In particular the procedure never discards a
transient visit just because it cannot recur.

[Reproduction script](../04-computation/experiments/rule30_hidden_phase.py),
using only Python's standard library, runs by both commands

```sh
python3 04-computation/experiments/rule30_hidden_phase.py
python3 -O 04-computation/experiments/rule30_hidden_phase.py
```

For \(b=1\), the counts of cyclic components containing marks, summed over
the parent sets at widths 2 through 20, are

```
1 1 1 1 1 2 2 3 3 3 6 8 12 16 20 20 20 28 0
```

The returned weight is 142. For \(b=0\) the respective counts at widths
2 and 3 are 1 and 0, with returned weight 3. The counts concern only
graphs reached by the recursion. They need no claim of minimal width.

As hostile controls, use the same integer encoding for finite initial
right halves, extended by zeros. For \(b=1\), seeds 65527 and 65501 give
the same first eight black readings 10101010 and respective white
readings 01000100 and 00010001. For \(b=0\), seeds 62 and 60 give common
white readings 000 and black readings 101 and 010. Exact recovery in a
single finite window therefore fails in both directions. Sharpness of
142 is open here.

## Transfer to period tests

If the first readings disagree \(d\) times, cut the other positions
into at most \(d+1\) matching intervals. The number of disagreements
on the second readings is at most
\[
                    (C_b+1)d+C_b,\qquad C_1=142,\quad C_0=3.
\]
Compare one history with its shift by \(2p\) ticks for any \(p>0\).
A period \(p\) on either phase past some onset forces at most \(C_b\)
lag-\(p\) defects on the following phase over the **entire infinite
tail**, hence eventual period \(p\) there too. This preserves every
eventual period, without requiring a uniform bound on the last defect.

If the alternating boundary is an actual full-line column, this would
give adjacent columns of common eventual period \(2p\). The inverse
formula
\[
                  x_{j-1}(t)=x_j(t+1)\oplus(x_j(t)\lor x_{j+1}(t))
\]
transfers that period to every column to the west with the same onset.
This is impossible because the leftmost black cell travels one site
west per tick. This last step is the standard adjacent-column argument
in the [Rule 30 Prize kit](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/lean/Ruliology/CellularAutomata/Rule30Jen.lean).
The white-phase conclusion alone also follows directly by the inverse
formula, since the OR ignores the neighbor at black times.

For comparison, the [submission archive](https://www.wolframcloud.com/obj/rule-30-prize/Agents/submissions)
includes R30-20261023-4767e0 bounding the language of visible readings,
and R30-20261124-6af182 studying the net and distance-two shell on
each phase. Here the observed bit is site one itself on the masked
phase. No formal Lean verification of this calculation is claimed.

## Recovering a phase in stationary histories

**PROVED from the finite bounds.** Consider any stationary law of the
pairs \((A_i,B_i)\) under the two-tick shift, with \(A\) the first
phase. It suffices that all its positive-probability finite words occur
in histories driven by the prescribed alternation. Use its stationary
two-sided version. There is a function of \(A_{-n+1},\ldots,A_{n-1}\)
predicting \(B_0\) with error probability at most \(C_b/n\).
In particular, almost surely the whole two-sided first phase determines
the second. The reverse holds as well by shifting the pairing one tick.

Indeed, for each length-\(n\) first word with positive probability,
choose any compatible second word. This predicts the latter with at
most \(C_b\) mistakes in the entire block. At some fixed offset \(i\)
the mean error is therefore at most \(C_b/n\). Translate that offset
to the origin by stationarity. The required first word sits within the
stated window. Along \(n=2^j\) the error probabilities sum to a finite
number, so these predictions eventually stabilize to the correct bit
almost surely, simultaneously at every integer translate.

This proves measurable mutual recovery and equal entropy rates. Even
without stationarity, conditional on a particular first word there are
at most \(\sum_{j=0}^{\min(C_b,n)}\binom nj\) possible second words.
Thus the extra information in the second word is \(O(\log(n+1))\)
bits. A stationary limit can lose a sparse set of defects, so measurable
recovery alone would not justify the earlier claim about eventual periods.
