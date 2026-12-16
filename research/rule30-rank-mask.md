# A binary observation cannot transfer periodicity across a free Rule 30 strip

**PROVED for controlled strips.** Fix \(h\ge2\) adjacent Rule 30 sites.
Allow arbitrary input bits immediately outside each end at each tick.
For **every finite-state encoder emitting one bit per tick**, there
is a strip trajectory with eventually periodic encoded output on which
at least \(h-1\) individual site traces are not eventually periodic.
This includes any nonlinear bit on the strip, a periodic schedule of
masks, and any bounded lookahead by delaying the output.

More generally the conclusion holds when the output alphabets follow a
periodic schedule of sizes \(q_1,\ldots,q_r\) with
\[
            \frac1r\sum_j\log_2 q_j < 1+2^{1-h}.                \tag{1}
\]
For a single raw column we also give a construction with **only an
eastern input free**, a specified primitive period, and arbitrary bits
on one phase of the visible neighbor. It can retain any fixed finite
part of the singleton history. It does not require a leftmost live
cell or a consistent infinite continuation eastward. The result
limits this proof method and leaves [Problem 1](https://www.rule30prize.org/)
open.

The inherited [seven-symbol obstruction](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-SEVEN.md)
constructs indistinguishable loops for coarsenings of one collision
observable. Here a uniform information lower bound supplies such loops
for arbitrary finite memory. For the actual singleton, two columns
cannot both be eventually periodic by the
[finite interior decoder](../05-knowledge/results/rule30_two_spatial_columns_finite_rim_decoder_20261211.md).
The distinction between the two models is essential.

## More than one bit per tick

Number sites \(0,\ldots,h-1\) with exterior bits at \(-1,h\).
Fix **any** initial strip. Use independent fair bits \(U_t,V_t\)
to prescribe respectively \(x_{t+1}(0)\) and the exterior input
\(x_t(h)\). This is possible since the left exterior bit must be
\(U_t\oplus(x_t(0)\lor x_t(1))\). Equivalently, both exterior streams
are independent fair bits, by this invertible chronological change
of variables. Write \(C,E\) for the histories at sites zero and one
at dates \(1,\ldots,n\). In bits,
\[
                  H(C,E)\ge n+(n-2h+2)_+2^{1-h}.               \tag{2}
\]

First, every row at \(t\ge h\) is uniform. Conditional on the row
\(h\) ticks earlier and on the intervening right inputs, the last
\(h\) left inputs map bijectively to the row. Solve from the deepest
site back. The earliest still unused left input reaches the next
target by a unique fastest path with XOR coefficient one, and no
later input reaches it. This triangular observation will also steer
a strip to a prescribed state below.

At date \(t+h-1\) the input \(V_t\) can reach site one by a unique
fastest path. Its effect is an XOR flip exactly if
\[
                  x_{t+j}(h-1-j)=0 \qquad(0\le j\le h-2).      \tag{3}
\]
At each gate the changed bit enters from the right and is transmitted
precisely when the old site bit is zero. These tests are independent
of \(V_t\) and all later right inputs by finite speed.

For \(t\ge h\) the tested bits are jointly uniform. Use the uniform
row at \(t\) and the independent future **exterior** inputs. The
leftmost addresses in that row are \(h-1-2j\). A nonnegative address
is a fresh row bit that enters with coefficient one. A negative address
\(-a\) instead uses the fresh left input at date \(t+a-1\). None
of these fresh bits occurs in any earlier test. This is the
[THM-4085 left-characteristic argument](../01-canon/theorems/THM-4085-rule30-left-characteristic-independence-and-haar-extremes.md)
on a strip. Thus (3) has probability \(2^{1-h}\).

In the chain rule for \(H(E\mid C)\), condition the term at date
\(t+h-1\) further on all right inputs before \(t\). Given these
and \(C\), the previous readings and the gate tests are determined.
The bit \(V_t\) is still independent and fair **in the prescribed
first-column coordinates**. The conditional distribution is uniform on (3)
and deterministic otherwise. Sum over \(h\le t\le n-h+1\) and add
\(H(C)=n\) to obtain (2).

## Equal output loops and the two endpoints

Include the machine state and schedule phase in the finite graph of
strip states. From the prescribed start enter a reachable strongly
connected component with no outgoing edge. Start at a fixed vertex
there. Every future choice of inputs stays inside. There are at least
\(2^{H(C,E)}\) distinct first-pair histories. The number of length-\(n\)
outputs times the number of possible end vertices is at most a fixed
constant times \(2^{n\sum_j\log_2(q_j)/r}\). Thus for large \(n\)
there are two paths with different first-pair histories, the same
output, and the same end vertex.

If any two site histories \(i<j\) agreed on these paths, the common
initial row and those two histories would determine the entire
interior between them by forward evolution. In particular sites
\(i,i+1\) would agree. Inverting to the west by
\[
     x_t(l-1)=x_{t+1}(l)\oplus(x_t(l)\lor x_t(l+1))
\]
recovers one more site at all dates strictly before the end.
The common **final** row supplies its last date at each step.
Induction recovers the entire first pair, a contradiction.

Append the same return path to both paths. At each visit choose either
loop according to a non-eventually-periodic binary sequence. Each
differing site has a phase of the common loop length reading that
sequence or its complement. No eventually periodic trace has such a
subsequence. Both loops emit the same output, proving the assertion.

## An explicit periodic center with a free visible phase

Place sites at all integers \(i\le d\), \(d\ge1\), allowing just one
input stream at \(d+1\). For **every**
\[
                   p\ge2d+1+9\lceil d/2\rceil
\]
we can prescribe a primitive period-\(p\) center from time zero and
realize *any* sequence \(z_n\) at the white-phase readings
\[
             (1-x_{pn+d}(0))x_{pn+d}(1)=z_n .
\]
Begin each block with the \(d\) eastern sites zero.

1. Hold the center white for \(d+1\) ticks. At the first tick put
   \(z_n\) at the eastern input, then zeros. Each site \(j=1,\ldots,d\)
   first reads this bit at offset \(d+1-j\) by the all-zero fastest
   path. This gives the displayed phase.
2. Hold the center black for \(p-2d-1\) ticks. During this stage choose
   the free input from an actual infinite right half obtained by
   appending zeros at the stage start. By the
   [nine-tick shield](rule30-balance-transport.md#why-the-product-contracts),
   the \(d\) sites end as the first \(d\) letters of \(0101\ldots\)
   regardless of the choice. The extension here matters for the
   cells nearest the free boundary.
3. Use zero eastern input and the unique \(d\)-tick steering word at
   the center that returns this fixed state to all zeros. The word
   exists by the same triangular bijection as in (2).

The central word is independent of \(z\) and has a unique longest
cyclic black run, since the steering suffix has length \(d\).
So its least period is \(p\). The inverse formula now defines all
western columns, one after another for all future times. For
non-eventually-periodic \(z\) all eastern sites are nonperiodic,
and site \(-1\) reads \(z_n\) up to complement at the displayed
phase. If a farther western site were eventually periodic, the finite
interior to the center would have periodic boundary inputs and hence
become eventually periodic, again impossible.

To match the actual singleton through age \(T\), first retain its
center and eastern data through the update at \(T\), then steer the
eastern state to zero in \(d\) ticks. A zero interval can delay
the first block to any later date. Inversion preserves the true
western cells at all dates \(t\) and sites \(-j\) with \(t+j\le T\).
Enlarging \(T,d\) covers any fixed finite space-time sample.

## Rank on sparse phases

Take \(p\) a power of two and start the blocks at time zero.
For \(n=2^{2l}+2^l b+a\), \(0\le a,b<2^l\), choose \(z_n=[a=b]\)
for odd \(l\) and \(z_n\) equal to the binary dot product of
\(a,b\) for even \(l\). Set unused bits arbitrarily. In the
[signed-cut notation](rule30-crossing-moments.md) use shell start
\(p2^{2l}\), width \(p2^l\), and height \(2^l\).
The center sign matrix has real rank one. For the
visible bit, selecting low indices \(pa+d\) yields the identity
in binary at odd scales and orthogonal Walsh signs at even scales.
Hence full binary rank is unbounded, and selected-phase effective
rank reaches \(2^l\) on even scales. This does not give full
effective rank growth. A fraction \(b_*>0\) of all low indices are
black center phases, giving identical constant visible sign rows
and bounding the full effective rank by \(b_*^{-2}\).

## Finite controls

Use [the checker](../04-computation/experiments/eight_rule30_mask.py).

```sh
python3 04-computation/experiments/eight_rule30_mask.py
python3 -O 04-computation/experiments/eight_rule30_mask.py
```

It checks all gate patterns for widths 2 through 8, including the
effect of flipping the exterior bit, and tests steering on all 508
starts at these widths. It tests both branches at 120 period and
padding choices through eastern width 24, checks three western
reconstructions and verifies Walsh orthogonality through order 128.
The proofs do not rely on the finite tests.
