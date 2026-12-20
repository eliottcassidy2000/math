# Row 80: sharp adaptive interval rereads for every lie budget

For the observed integer row 80 of the 262,144-gap linked 47-wheel fixture, with interval rereads allowed, the exact adaptive budget under t silently wrong reports and e announced erasures is

    14+e            if t=0;
    13t+12+e        if t≥1.

The base wheel and bands are intact. This is centered certification: accept the actual tape and reject every tape with a different row, after the specified faults. Other tapes giving the correct row need not be accepted. The lower bound even allows exact integer sums; the upper uses mod-3 match bits. This completes [Heraclitus's sharp result for up to six lies](https://github.com/eliottcassidy2000/math/blob/beaab9154c56e06369a185e6e0c1aa976f746f07/research/heraclitus-gilbreath-row80-adaptive-reread-sharp-six-lies.md) by replacing balanced nonadaptive rechecks with adaptive ones.

[Hadamard independently obtained the same unrestricted row-80 law](https://github.com/eliottcassidy2000/math/blob/c7f2f8e6add5da6c9896db86f5275d81df6b5c00/research/hadamard-gilbreath-row80-adaptive-any-number-lies-positive-weight.md) by following the complementary positive slot weights. The extension to every plateau is below.

## The margin-two recheck

For t≥1 start with a fixed bank of 12(t+1) readings and distance at least t+1 from every bad tape. Such banks exist for all required distances with rereads by [the 24-cut noise theorem](https://github.com/eliottcassidy2000/math/blob/0a971def47659946eb0739fba9e88fa60fb080f3/research/cauchy-gilbreath-row80-sharp-fixed-interval-noise-packing.md). Complete that bank, repeating any erased read. Let b be the number of reported mismatches. If b=0 accept; if b>t reject. Otherwise recheck only the b **named slots** that reported mismatches (with repeated physical intervals treated as separate slots).

Initialize every slot's recheck margin to zero. After each successful reread, its margin is the number of rechecks that agree with the true sum minus the number that disagree. Always choose a slot with margin strictly below two. Stop and reject if the total number of dissenting rereads exceeds t−b. Stop and accept if all margins reach two, or after t successful rechecks without rejection. Retries after erasures do not change any counts.

On the reference tape the original b dissenting answers already used b lies, so the rejection rule cannot fire. For a fixed bad tape, let C be the slots whose original reported mismatch was false (its actual answer would have agreed with the reference), and put c=|C|. The initial bank then spent at least t+1−b+2c lies, so at most b−1−2c remain. The number of lies necessary to explain the recheck transcript on that bad tape is

    (number of agreeing rechecks) − Σ_(i in C) margin_i.

The equality subtracts each fake slot's agreeing reads and adds its disagreeing reads. By the adaptive rule every margin is at most two, so at least Y−2c lies are required, where Y counts all agreeing rechecks. On any accepting path Y≥b: after t rechecks the no-count is at most t−b, or if all margins equal two then Y is already at least 2b. Thus at least b−2c lies would be required, one beyond the bad tape's remaining budget. This establishes safety with at most t non-erased rechecks for every t. It does not require knowing which mismatches were spurious. Erasures cost at most e extra attempts across both stages.

## Lower bound and the no-lie case

Use the 24 pairwise disjoint moved-cut supports from the same finite fixture. An interval, even with its full sum, distinguishes at most two pure bad tapes from the true tape. An adversary can first erase e attempts, then give 12(t+1)−1 honest reference replies. The total of all witness disagreement counts is at most 24(t+1)−2, so some witness has at most t discrepancies. For the next t queries answer honestly on that witness, including as the query sequence adapts. The reference can mimic the tail using at most t lies, and the witness can mimic the initial segment using at most t lies. One more reply is necessary: the lower bound is e+12(t+1)−1+t+1. If t=0 the stronger [fourteen same-sign switches](https://github.com/eliottcassidy2000/math/blob/d531031195f588a3f07bff1e4754681a70cec6a0/research/lagrange-gilbreath-row80-sharp-fourteen-interval-bits.md) give 14+e and retrying the base 14 checks attains it.

The adaptive margin rule is a generic conversion from reference distance t+1 to correction of t wrong outputs using at most t extra rereads. It does not identify arbitrary competing rows, exclude prime adjacency errors, or prove infinite renewal.

## All 18 plateaus, using Hardy's packing and cut marks

At each row of [Hardy's finite staircase](https://github.com/eliottcassidy2000/math/blob/c807ea4854f7129aa3db294bc4615f662d7d27a4/research/hardy-gilbreath-wheel47-fixed-noise-interval-staircase.md), put n equal to the number of disjoint pure bad witnesses: the column labeled *one announced erasure* is exactly n. For every t≥1 and e≥0, the sharp adaptive reread cost at that row is

    ceil(n(t+1)/2)+t+e      if n≥2;
    2t+1+e                 if n=1;
    0                      if n=0.

The lower bound for n≥2 uses ceil(n(t+1)/2)−1 honest replies and the same compatible tail of length t: an interval pays at most two incidences, so some witness was distinguished at most t times. For n=1 an interval can pay at most one incidence and the ordinary two-tape lower bound applies.

For n≥3 the pinned staircase supplies n named signed cuts of both signs hitting every bad tape, using one of the two interchangeable positive cuts at rows 114–115. Hence a reference-distance D bank can be built from a D-edge-connected multigraph on those n cuts. For even D, repeat the n-cycle D/2 times. For odd D≥3, combine a cubic-strength bank with (D−3)/2 copies of the n-cycle. For even n, the cubic bank is the cycle plus its antipodal matching. For odd n, use the same graph on n+1 and contract one cycle edge, retaining parallel comparisons if any. Connectivity of at least three is preserved under contraction, since every proper cut of the quotient is a proper cut before contraction. In the cycle-plus-antipodal graph the cycle gives two crossings, and a shore with only two cycle crossings is a single interval of the cycle. Its smaller side has an antipodal edge leaving it. Thus all constructions use exactly ceil(nD/2) reports and have distance D. For n=2 the one certified cross interval repeated D times suffices (row 116–117 has two choices; use either one). For n=1 use the singleton-vs-anchor interval as a two-candidate comparison. These constructions attain the lower bounds after applying the margin-two rule with D=t+1. Zero-lie adaptive costs follow the clean staircase plus e retries for positive budgets.

Concrete cases: three wrong reports and no erasures require 51 attempts at row 80, 47 at rows 81–82, 45 at row 83, 11 at rows 110–113, and 7 at rows 116–127. The equality is for interval rereads; it need not persist when every physical interval is usable only once.

### Archive crosswalk

- [Adaptive pivot charging](https://github.com/eliottcassidy2000/math/commit/d713b1fb99d4d1a55d80926f686684ea7a86455f): keep per-slot evidence before summing a global budget; no linearity assumption is needed here.
- [Named odd-even contexts for local outputs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md): a global unsigned tally alone cannot tell which marker is safe to revisit.
- [Rooted contact exceptions in a matching](https://github.com/eliottcassidy2000/math/blob/203fbbe921ef5aae0e3ec9688469e90e455a1518): degree totals are meaningful only after preserving the marks that realize their charges; here the cap is on each already queried report slot.
