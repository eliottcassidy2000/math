# The Collatz phase-slip clock

2026-12-02. A restriction on any hypothetical never-crossing positive orbit, and an exact small-start census. No proof of Collatz.

## Unlikely sources, and what they contributed

The old [Lonely Runner Farey roof](../../../04-computation/lrc_farey_roof_apmaxgap_opus_S134.py) suggested retaining a one-sided rotation boundary rather than measuring time uniformly. The [square-sum port work](../square_sum_ports_20261023/README.md) suggested contracting stretches where no information is gained, but keeping the actual boundary alignment. The [sparse factorial moments](../../../01-canon/theorems/THM-2173-sparse-projective-factorial-moment-floor.md) and [Kakeya/Falconer support versus fibers](../../../07-reflections/finite-field-kakeya-falconer-lrc-carrier-s659.md) suggest treating sparse defects and their residue fibers separately. These are transfers of techniques, not reductions between conjectures.

## The third clock: count a tick only when an odd step comes early

Use the shortcut map. At zero-indexed input time t_j of the j-th odd step, put
\[
L_i=\lfloor i\log_2 3\rfloor,\qquad d_j=L_{j-1}-t_j.
\]
Before the first coefficient crossing d_j≥0. The [sharp suffix envelope](../collatz_sharp_suffix_envelope_20261202/README.md) spends every odd step as late as it can: d_j=0. Tick the new clock only when d_j>0; keep the height d_j if needed. A tick is not an odd step or a graph split. It is a defect from the extreme schedule. At a horizon with s odd steps, the normalized intercept shortfall from the envelope is
\[
\frac{Q_s-B_s}{3^s}=\frac13\sum_{j=1}^{s}2^{-\{(j-1)\log_2 3\}}(1-2^{-d_j}).
\]
Here B_s is the full intercept at the horizon, not the intercept at time s. Every tick costs at least 1/12. Therefore if an actual first-crossing word could fail descent, at k=L_s+1, D=2^k-3^s and start n, its number of ticks is at most floor(12(Q_s-Dn)/3^s); a negative margin rules it out at once. In particular, a nonnegative normalized margin smaller than 1/12 leaves just the all-latest schedule, with its single residue class mod 2^k.

Moreover d_1=0 and d_(j+1)≤d_j+1, because L increases by one or two and odd times increase by at least one. Fix the set of i tick indices. Each maximal run of r tick indices starts at height 1 and has positive heights increasing by at most one, so has at most Catalan C_r possibilities: these are exactly the preorder depth sequences of the r nonroot vertices of a plane tree, without imposing the extra L-increment and feasibility restrictions. Thus at most binomial(s,i)4^i of the first-crossing words have i ticks. This bound makes a small margin a sparse enumeration problem, not a full parity-word search.

## A binary shadow locates the first tick

The infinite latest word has odd inputs precisely at L_0,L_1,... . Define
\[
\xi=-\sum_{i\ge0}2^{L_i}/3^{i+1}\quad\text{in }\mathbb Z_2 .
\]
By the usual [Terras parity-cylinder correspondence](https://matwbn.icm.edu.pl/ksiazki/aa/aa30/aa3034.pdf), this is the unique 2-adic input for that infinite word. One can see it directly in the affine formula: modulo 2^h the sum only needs terms with L_i<h, and dividing the intercept by the odd multiplier gives exactly the negative residue prescribing the prefix. Two inputs have matching first h parities iff their first h low bits match. Consequently v₂(n−ξ) is exactly the time of the first discrepancy from the infinite latest word. For a positive start with a first crossing, this is either its first premature odd, or the even step ending coefficient activity if no odd came early. Computing the first few digits of the shadow can skip a matched prefix of clock events, not certify descent on its own.

## The tightest infinite schedules cannot come from positive integers

Suppose a positive integer n never crosses below coefficient one. Its orbit must have infinitely many odd inputs and cannot repeat: a true periodic portion at a positive value contains an odd step and satisfies A x+B=Mx with B>0, hence A/M<1. Repeating it must eventually take the accumulated coefficient below one.

For each of the first s odd inputs with d_j≤b, its value x_j satisfies
\[
 x_j=\frac{3^{j-1}}{2^{t_j}}\left(n+\frac{B_{t_j}}{3^{j-1}}\right)
 <2^{b+1}\left(n+\frac{Q_s}{3^s}\right).
\]
In this formula B_{t_j} is the intercept *by time t_j*. The bound uses feasibility and the fact that the normalized envelope Q_i/3^i is increasing. All the x_j are distinct odd integers. There are at most 2^b(n+Q_s/3^s)+1 odd integers in the indicated range. Since Q_s/3^s=s/(6 ln 2)+o(s), it follows that
\[
\liminf_{s\to\infty}\frac{\#\{j\le s:d_j>b\}}{s}
\ge 1-\frac{2^b}{6\ln2}.
\]
For b=0 this forces at least 75.95% premature odds in the limit inferior; for b=2 it forces at least 3.82% of odds to come **three or more** steps early. In particular the latest 2-adic shadow is not a positive integer, and no positive never-crossing input can eventually stay within two steps of the latest schedule. This uses the actual spacing and distinctness of positive integer states, not just the mass of a residue cylinder. It does not exclude schedules that spend enough time far from the ceiling.

## Exact small-start test

Replay checks every 2≤n≤1,048,576 with integer arithmetic. The longest first coefficient crossing took 183 shortcut moves. The unconditioned envelope fails to certify only three starts. Each is far from maximal, and the prefix envelope certifies descent strictly before the crossing when conditioned on the indicated odd total:

| n | odd total s | time of first crossing | phase slips | initial shadow agreement | shortest certified prefix length from this envelope | actual landing |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 27 | 37 | 59 | 33 | 5 | 17 | 23 |
| 47 | 34 | 54 | 30 | 2 | 39 | 46 |
| 63 | 34 | 54 | 30 | 2 | 35 | 61 |

Each true intercept is less than 35% of its worst-case value Q_s. Of all starts in range, 47 gives the closest actual ratio B_s/(Dn), about 0.7134. No actual first-crossing failure occurs in the scan. The prefix lengths above do not predict s; they quantify how soon the *correction bound*, given s, is secured.

The next use of this clock is to combine the residue of the latest word with a small slip budget at a dangerously small D, without scanning all first-crossing words. For other realizer restrictions see [De Jesús's preprint](https://hexagonmath.org/pdf/2611.00459v4). Run node replay.js for the small-start census and independent 2-adic shadow computation.
