# Eight views of a missing bit, from prime orientations to Rule 30

**Main result.** For the direct \(6\to4\to3\to2\) branch of a first
Gilbreath failure, a test on the actual primes leaves at most
\(\log_2 X+O(1)\) possible endpoints through index \(X\), across
**all** entrance depths together. The [proof and a version using one
shallower row](gilbreath-orientation-record.md) use two pieces of data
that different reconstructions must share. They are the start of a
suffix of multiples of 3 and the date of a record run of zero wall
bits. At an individual surviving endpoint, agreement with the true
prime orientations is still **OPEN**.

## An executable cutoff from the actual gaps

**PROVED.** Write \(q_0=3,q_1=5,\ldots\), \(g_i=(q_{i+1}-q_i)/2\)
and let \(L_N\) be the longest contiguous run of entries \(2\bmod4\)
in \(g_0,\ldots,g_N\). Use \(s\) for the last 1 before a terminal
zero in the Rule 90 wall \(w_t=(D^t g)_0\bmod2\). For the single-row
test one can take exactly
\[
                     R(N)=\min(s,L_N).
\]
Reject immediately if \(R<2\). Indeed the [core](gilbreath-six-collatz.md#what-is-forced)
has \(u\) consecutive such gaps. The earlier
[fixed-depth gcd lemma and span argument](gilbreath-three-decreases.md#application-to-the-path)
apply to **any** such run. At its final prime \(Z\) it has span
\(O(Z^{21/40})\), hence length \(O(Z^{21/40}/\log Z)\) by
Brun–Titchmarsh. Bounded starting cases cost a constant and
\(Z\le q_{N+1}\asymp N\log N\), giving the required power cutoff
uniformly. The finite algorithm needs no unknown analytic constants.

At this \(R\) use the last nonmultiple of 3 in row \(R\) through
\(N-R\). It must be \(N-s-1\). The zeros ending at \(N\) must also
set a new run-length record since \(R\). Retain only the first
matching endpoint for each \(s\), as justified by the single-row
proof. This uses only gap residues to select the depth. Integer
differences are still needed for the marker.

**FINITE-EXACT.** The [prime replay](../04-computation/experiments/gilbreath_eight_orientation_primes.py)
uses all \(0\le N<2^{20}\) through \(q_{2^{20}}=16{,}290{,}089\).
There are 524,594 zero wall bits. Of these, 524,570 have \(R\ge2\).
The maximum \(L_N\) is 10. Exactly 15 pass the record test and
none pass the marker test, even before first-hit selection. Every
integer row used is cross-checked against the binary Pascal formula.
The [integer controls](gilbreath-orientation-record.md#reproduction)
show both positive and rejected instances. This replay tests the new
method. The [previous finite exclusion](gilbreath-six-sparse-grids.md)
already goes further, to prime endpoint \(10^{16}\).

    python3 04-computation/experiments/gilbreath_eight_orientation_primes.py
    python3 -O 04-computation/experiments/gilbreath_eight_orientation_primes.py

## The eight views and their limitations

| View | What transfers | What remains to resolve |
|---|---|---|
| 1. Collatz parity itinerary | An ordered word of \(u\) orientations fixes one residue modulo \(2^u\). An integer fold selects at most one lift in either direction. | The unconstrained Collatz map allows both lifts. The actual prime bins supply the constraint. |
| 2. Prime residue classes | [Consecutive primes in class 7 or 23 modulo 30](gilbreath-orientation-prime-packets.md) force many simultaneous errors. Changing a sign makes the alternative divisible by 5. | The packets cover depths of order \(\log\log X\) uniformly in location. An outside gap can affect a deeper cone. |
| 3. Competing depths | [Disjoint window counts](gilbreath-orientation-overlap.md) separate any two possible depths. Their deficient error counts cannot both be small on the same interval. | A single exceptional depth can escape this comparison. |
| 4. Rule 90 and integer multiples | [Overlapping supports](gilbreath-orientation-switch.md) pin a common start. The [record test](gilbreath-orientation-record.md) then forbids repeating that start. | Only a logarithmic list remains. A contradiction at one isolated endpoint needs a further test. |
| 5. Rule 30 delay | The [longest terminal match](rule30-eight-center.md#exact-period-cost) gives the sharp finite onset-plus-period bound 8,388,584. | An unspecified later onset escapes any one finite prefix. |
| 6. Eight children at every scale | [All 255 XORs](rule30-eight-center.md#every-node-every-nonempty-parity) at each of 37,449 nodes work in ordinary, Collatz and Pascal coordinates. Whole-state comparisons give over 524,000 states in either binary reading direction. | A period-nine control passes the local test forever. Unbounded rank of the larger matrices would imply nonperiodicity. |
| 7. Hidden phase | [Two neighboring histories](rule30-hidden-phase.md) beside alternation disagree at most 142 times on one phase given the other, or 3 times in reverse. | Both neighboring phases must be aperiodic if the center alternates. Excluding that center is a separate problem. |
| 8. Information across a spatial cut | [Seven-site integer certificates](rule30-eastern-moments.md) bound the ambiguity left by a center word. A left spatial entropy rate above 0.29 in one limiting seed distribution would imply nonperiodicity. | The positive rate is unproved. Even normality would leave the general machine lower bound open. |

The concurrent [integer lift construction](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ORIENTATION-LIFT.md)
identifies the zero-window condition and two additional forbidden
words for the \(4\to3\) switch with earlier payments free.
It shows why the actual integer prime data matter. Its binary
coordinates prescribe parity of half-gaps, while the orientation
decoder here fixes the ordered \(6k\pm1\) bins as well. Positive
integer lifts need not realize those bins or a prime sequence.

A precise remaining target is to show that at every sufficiently
late record passing the marker test, the **unique** depth, if any,
with all \(u-1\) apices 1 modulo 3 either has no possible core or
predicts a wrong sign. This is a sufficient target for the direct
branch. It would still leave other Gilbreath branches. No solution
or submission to the [Rule 30 prizes](https://www.rule30prize.org/)
is claimed.
