# Exact enumeration of run-minimizing homogeneous Collatz words

**Proved in the positive two-color endpoint chart.** Fix a feasible primitive direction \((A,B)\), an optimal omitted spectrum, and a clock \(m\). Assume all underlying prime-power clocks \(q_i=p_i^{e_i}\) have distinct odd primes. Use \(c\ge4\) in the one-type case or \(c\ge3\) in the mixed case. Then the number of cyclically distinct run-minimizing primitive words is
\[
  \frac1m\binom{A-1}{c-1}\binom{B-1}{c-1}
  \begin{cases}
    4\displaystyle\prod_{i=1}^c p_i^{q_i/p_i},
                &\text{all-clock groups of a single type},\\[3pt]
    F(\mathcal P)F(\mathcal T), &\text{nonempty pure and twisted groups},
  \end{cases}
\]
where for a group \(\mathcal D\) of at least two clocks, and for a singleton \(q=p^e\), respectively,
\[
 F(\mathcal D)=4\prod_{i\in\mathcal D}p_i^{q_i/p_i},
 \qquad
 F(\{q\})=\sum_{\ell=1}^{p-1}\binom p\ell^{q/p}.
\]
Words are identified under rotation of the expanded \(U,V\) letters only, not reversal or exchange of the letters. This is enumeration at fixed direction and spectrum, not a conjecture about values of actual Collatz trajectories.

For example, if every \(q_i=p_i\) is prime and there is one group, the count is \(4\binom{A-1}{c-1}\binom{B-1}{c-1}\) in the pure case and half as large in the all-twisted case. At shortest length \((A,B)=(c,c+1)\) these are \(4c\) and \(2c\).

## 1. Exactly which marked charts are counted?

The [one-type rigidity theorem](collatz_second_run_gap_all_widths_idle_plateau_20261210.md) says that a minimizing chart has no idle slots; it is a contiguous cyclic arrangement of active blocks, with each block repeating an identical height function. The marked boundaries touch, the order is the pendulum cycle, and every amplitude is saturated. In the [mixed result](collatz_mixed_clock_exact_second_gap_20261210.md#3-rigidity-and-the-actual-gap-in-arbitrary-width), the same conclusion holds with one pure block-group and one twisted block-group, internally ordered by their respective optimum paths. A singleton group may have any allowed binary amplitude. Even it cannot vary its height function between copies at the minimum, because that variation has a strictly positive plateau/transition cost.

For the one-type chart mark the cut immediately before the smallest prime's block. For a mixed chart mark the cut entering the pure block-group from the twisted group. Fix a time origin at that cut, and set the relative minimum height of its first slot to zero by translation. There are exactly \(\binom{A-1}{c-1}\) choices of the positive block sizes along the horizontal cell, and exactly \(\binom{B-1}{c-1}\) choices of the positive width of each successive height interval. These determine the baselines because successive extrema touch, including the last one at height \(B\). Every such list is valid; copies of the same active height function within each block create no idle gaps.

## 2. Counting the phase functions and their orientations

A binary flag on a prime-power axis \(q=p^e\) has only primitive-order nonconstant Fourier terms iff its number of ones in each of the \(q/p\) fibers modulo \(q/p\) is the same integer \(\ell\). Indeed reducing modulo \(q/p\) annihilates all nontrivial characters exactly when those fiber counts are constant. Since every lower order divides \(q/p\), this is precisely the required Fourier condition. With \(1\le\ell<p\) the flag is nonconstant and has exact order \(q\). Thus there are \(\binom p\ell^{q/p}\) flags at that amplitude. In the twisted case the odd parity row complements the even flag, so the count does not change. Saturation allows only \(\ell=1,p-1\), giving \(p^{q/p}\) flags for each specified phase sign.

With the cut fixed, the one-type pendulum has two distinct oriented orders. For each, the optimal edge-sign assignment is fixed (all edges favorable, or just the least edge unfavorable in the frustrated case), and its realization by the slot signs has exactly two global phase choices. This gives the first factor \(4\). For a mixed group with at least two clocks, the optimal path is similarly unique up to reversal (adjoin the dummy zero to the unique pendulum cycle); its two endpoint orientations and two global sign choices give a factor \(4\) independently of the other group. A singleton has no order or sign coupling and contributes all \(1\le\ell<p\) flags, giving the second formula for \(F\).

## 3. Forgetting the time origin divides by exactly \(m\)

Translate the cell index \(k\) by \(t\bmod m\). It shifts each pure or twisted axis modulo its prime power, and in a singly even clock an odd shift also complements every twisted even-row flag. This is a free action: an unchanged phase chart would have a horizontal time period dividing \(t\), but its exact primitive Fourier orders have least common multiple \(m\). Equivalently every unchanged odd-axis flag forces its prime power to divide the shift, and a twisted flag cannot be unchanged by an odd shift because its even and odd means are unequal.

These are all the identifications. From a cyclic word form its monotone periodic staircase. Its horizontal slot height functions determine the clock labels by their nonconstant Fourier orders. Hence the distinguished boundary is recoverable modulo \(A\), and every placement at that boundary in one primitive period differs by a whole cell shift. The vertical normalization then recovers all baselines and the phase chart, and the vertical steps are uniquely the rises between consecutive horizontal edges. Thus no geometric freedom or further quotient remains. In particular if a starting letter is retained, multiply the displayed count by \(m(A+B)\) because the word is primitive; if the start must be a horizontal-run onset, multiply instead by the common minimum number of horizontal runs.

The [cyclic replay](../../04-computation/experiments/collatz_enumerate_minimizing_cyclic_words_20261210.js) produces all 16 pure, eight twisted, and 12 mixed representatives on three small prime-clock examples, checks literal primitivity and rotation, and verifies invariance under explicit clock rephasings. This distinguishes the phase choices of a marked chart from the cyclic word that they encode.
