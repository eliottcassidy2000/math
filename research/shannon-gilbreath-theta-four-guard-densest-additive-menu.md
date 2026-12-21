# Densest four-guard additive theta chart: ceiling 31 beats ceiling 23

2026-12-21 Shannon. Extends [Hadamard's sharp four-guard theta lift](https://github.com/eliottcassidy2000/math/blob/90aa1fb963e09aeffbe65885cfc0df589455a6b2/research/hadamard-gilbreath-theta-optimal-guards-force-wheel-phase.md) and [Euler's all-four-menus theorem](https://github.com/eliottcassidy2000/math/blob/7fd5e2a984afc228682550e6ceb3e50060e85129/research/euler-gilbreath-theta-all-four-guard-menus.md). The optimal smallest prime ceiling and optimal density are different questions.

Fix the six actual-theta templates at wheel phase 271. For each four-prime menu P containing 17, consider the uniform four-dimensional bank of additive root phases modulo product P: choose three bottom roots and one common upper-minus-lower difference. A chart is successful if every retained form avoids divisibility by these primes and every omitted wheel site has at least one guard divisor. The exact maximum success density over all four-prime menus is
```
9 / (13·17·23·31)^4 = 1.4598737355624382e−20,
```
attained uniquely at {13,17,23,31}. The sharp-ceiling menu {13,17,19,23} has just one chart and density 1/(96577)^4 =1.1494898938777313e−20. Thus adding a slightly larger prime increases raw guard-chart density by about 27%. This density is of modular phase assignments, **not** a probability estimate for simultaneous primality of the 66 forms.

## Reduction to exact integer mask arithmetic

For each of the six tapes write its five omitted sites as a five-bit mask; concatenate into 30 bits. Every tape requires exactly five covered sites. Direct even-offset differences show that only 17 can double-strike either lower corner, and especially the lower-middle tape forces 17. The three upper tapes may also double-strike at 29. In the upper-left tape the 17-double and 29-double share +76. Hence (i) every lower corner needs two strikes from 17 and one from each other prime, with no overlap; (ii) the upper-left corner has to be struck by *every* guard; (iii) if 29 is absent, every upper corner also needs two strikes from 17 and one from each other prime. These necessities use only the named holes, not an assumption of additive phases.

To enumerate possible prime-local masks, choose common difference delta mod p, then for each column choose one bottom phase b, with upper phase b+delta. Discard any retained-site collision, then record the mask of covered holes. Impose the necessary restrictions above. Every remaining mask determines its phases uniquely: each bottom corner is struck and so is the upper-left corner, which pins delta. Hence mask counts equal chart counts.

Without 29, all successful masks are pairwise disjoint, so compute complement in the 30-bit full mask and look up the last guard. With 29, enumerate the masks of 17 and 29 first. Their OR leaves at most two holes per tape if any completion is possible. For either of the remaining primes precompute the number of its masks containing each submask; then each mask of the other prime requires one complement lookup. This counts overlapping top strikes exactly, not just disjoint covers.

## All-menu cutoff sharper than 156

For a guard p>=79, there are no double strikes since two distinct even offsets in [0,78] cannot differ by a nonzero multiple of p. Every successful local mask must strike each bottom corner and the upper-left corner. Those offsets pin the common delta as an even integer in [−78,78]. When a resulting upper phase is tested against any retained or omitted site, the integer comparison is even and lies in [−156,156]. For p>=79, equality modulo p in this range is equivalent to equality (a nonzero even multiple of odd p would have magnitude at least 2p>156). Thus identical mask sets and multiplicities apply to all primes at least 79. It suffices to test primes 13..73 and the three representatives 79,83,89: any larger prime can be replaced by a smaller unused representative, preserving numerator while strictly lowering denominator.

The finite count covers all menus; the top twenty results are:

[{"Q":[17,13,23,31],"sum":9,"pprod":157573,"density":1.4598737355624382e-20},{"Q":[17,13,19,23],"sum":1,"pprod":96577,"density":1.1494898938777313e-20},{"Q":[17,13,23,37],"sum":9,"pprod":188071,"density":7.193747240180317e-21},{"Q":[17,13,23,29],"sum":3,"pprod":147407,"density":6.354023611267933e-21},{"Q":[17,13,23,41],"sum":9,"pprod":208403,"density":4.7711892553558435e-21},{"Q":[17,13,19,29],"sum":1,"pprod":121771,"density":4.548042452612727e-21},{"Q":[17,13,23,43],"sum":9,"pprod":218569,"density":3.943558142577934e-21},{"Q":[17,13,19,31],"sum":1,"pprod":130169,"density":3.483130339132929e-21},{"Q":[17,19,23,31],"sum":8,"pprod":230299,"density":2.8439488313999905e-21},{"Q":[17,13,23,47],"sum":9,"pprod":238901,"density":2.762934815083934e-21},{"Q":[17,13,29,31],"sum":4,"pprod":198679,"density":2.5671552264299057e-21},{"Q":[17,13,31,37],"sum":10,"pprod":253487,"density":2.4220172595958538e-21},{"Q":[17,13,19,37],"sum":1,"pprod":155363,"density":1.7163648234737476e-21},{"Q":[17,13,23,53],"sum":9,"pprod":269399,"density":1.7086715653207432e-21},{"Q":[17,13,31,41],"sum":10,"pprod":280891,"density":1.606381533774946e-21},{"Q":[17,19,23,37],"sum":8,"pprod":274873,"density":1.4013985291142813e-21},{"Q":[17,13,31,43],"sum":10,"pprod":294593,"density":1.3277316489791084e-21},{"Q":[17,13,29,37],"sum":4,"pprod":237133,"density":1.2650043202626524e-21},{"Q":[17,13,19,41],"sum":1,"pprod":172159,"density":1.1383637943642021e-21},{"Q":[17,13,23,59],"sum":9,"pprod":299897,"density":1.1126383476900278e-21}]

For exact comparison use integer cross multiplication of numerator times the opposite fourth power, not floating ranking. The complete sorted candidate list was verified in the replay below.

This is a structural optimization of the same actual theta bank, not a new prime-tuple conjecture. It relates the old diagonal phase tests to a literal multi-prime coverage polynomial; the best low-ceiling proof and the most plentiful guard search need not pick the same primes.

## Archive translations

* [Odd multiplication-table wedge](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md): bounded integer representatives prevent modular wrap cases from being confused with actual crossings.
* [Prouhet error-erasure ideal recovery](prouhet-robust-ideal-recovery-before-radix.md): the complement lookup handles simultaneously shared constraints, instead of paying for the same overlap twice.
* [Actual theta modular phase repair](shannon-gilbreath-actual-theta-modular-repair-and-fault-budget.md): guard density, observed phase repair and integer additive placement are three separate tests.

Exact winner comparison over 816 menus completed by cross multiplication, with no ties for first place.
