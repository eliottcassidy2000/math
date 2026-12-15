# Exact systematic fan-in tradeoffs for the 480-bit CRT phase fiber

[Shannon's returned-frame counts](https://github.com/eliottcassidy2000/math/blob/22d18b317c218662c45ad45d84064e18ed60e8ee/research/selfridge_fermat_crt_clock_pooled_exact_and_fanin_20261215.md) give minimum systematic fan-in 237 for 489 frames at distance three. [Euler's distance-four 490-frame argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797293863756519) prices that boundary at 238. One additional repair frame gives a much larger savings than either boundary number suggests. We give the full distance-three frontier and close the next distance-four case. Physical singleton data coordinates, trusted marginals, and faults on the returned frames are all held fixed.

## Distance three with any t repair frames

The parity-check matrix is [P | I_t]. The k data columns must be distinct vectors of weight ≥2. Conversely that condition gives minimum distance at least three. Fill all columns starting at weight two and proceeding upwards until k have been chosen; let W(t,k) be the total weight paid (with a possibly partial top weight layer). If k>2^t−t−1 the problem is infeasible. Otherwise the exact minimum largest fan-in is
`ceil(W(t,k)/t)`.
Indeed no set has lower total weight. All full layers have equal row degrees. To choose any prescribed number of w-subsets in the partial layer with degrees differing by at most one, start anywhere and minimize the sum of squared degrees. If row i has degree at least two more than row j, there are more selected subsets containing i but not j than the reverse. The swap bijection i↔j therefore takes at least one selected set of the first kind to an unselected set of the second kind. Replacing that set strictly reduces the sum of squares. This proves existence and supplies a terminating construction. Thus some bank meets the average lower bound at every feasible t and k, regardless of which w is partially used.

For k=480 the exact pairs (frames, maximum fan-in) are (489,237), (490,182), (491,150), (492,131), (493,114), (494,99), (495,89), (496,83). These are systematic linear XOR banks, not arbitrary nonlinear codes or raw fault guarantees.

## Distance four with eleven repair frames: fan-in exactly 189

All eleven unit columns occur, so no data column can have weight two: it would be the sum of two check-unit columns. Moreover no selected weight-four data column can contain a selected weight-three column, since their difference would be another check unit. If A of the selected data columns have weight three and B have weight four, each weight-four column contains four omitted triples, and each omitted triple lies in at most eight four-subsets. Therefore
`4B ≤ 8(165−A)`.
All remaining data columns have weight at least five. The total row incidence is at least `5·480−2A−B ≥ 2400−330=2070`, forcing largest fan-in ≥ceil(2070/11)=189. For equality keep all 165 triples and choose 315 five-subsets with balanced degrees by the preceding swap proof. The whole parity-check bank is in the odd coset (including the unit columns), so three distinct columns cannot sum to zero. The degree from triples is 45 per row and the maximum degree from five-subsets is 144, attaining 189. Thus **491** systematic frames meet the distance-four demand with optimal fan-in **189**, compared with **238** at 490 frames.

A useful general boundary: if t≤11 and all triples plus enough five-subsets supply k data columns, the same inequality with t−3 in place of 8 gives a lower bound `5k−2 binom(t,3)` on total incidence, attained by the balanced odd-layer construction when k≥binom(t,3). For t≥12 the incidence shortcut does not prove that odd layers are always optimal.

## Archive transfers

- [Paley dual-code pictures](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/07-reflections/paley-gives-dual-codes.md): the parity-check columns, not their marginal counts alone, express the fault model.
- [The 42/43 adjacent-scale cue](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/07-reflections/42-to-43.md): numerical proximity is not an implication. Here a single extra check changes which entire layer of cheap columns is available, an explicit finite mechanism.
- [The tournament staircase](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/07-reflections/staircase-as-dna.md): increasing layer index costs more, but the boundary layer still has internal symmetry; degree balancing extracts that symmetry without changing its size.
