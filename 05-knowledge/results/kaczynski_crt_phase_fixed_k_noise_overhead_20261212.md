# Physical phase probes attain r + k log₂ r + O_k(1)

2026-12-12. In the [Hadamard phase families](hadamard_crt_independent_phase_bits_sharp_raw_probe_lower_20261212.md) every subcube-membership question is a physical integer triple count. [Euler's fixed-k bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797051973372079) used lie-resilient ordered search and left an O_k(log log r) term. Using ordinary ordered search with a separately verified outcome removes that term. No parity query or additional value from a triple count is used.

With r≥1 bits and k≥1 lies, an adaptive decoder uses at most
```
                 r+k ceil(log₂(r+1))+k(k+2)
```
physical queries. For fixed k the binary sphere bound is r+k log₂ r−log₂(k!)+o(1) as a real lower bound. Thus the optimal order of the remainder is bounded in r. The exact additive constant for k≥2 is not claimed.

## Spend corrections and discovered false searches from one pot

Read all r individual bits once to get a tentative word. Let E₀ be its actual number of errors. Exactly E₀ of the budget was consumed on those first r reads.

For j=0,…,k−1, perform the following round, unless already certified:

1. Search, as if the replies were honest, for the leftmost disagreement between the hidden and current tentative words, with a sentinel for no disagreement. This ordered search costs at most ceil(log₂(r+1)): asking whether it lies beyond coordinate t is precisely the conjunction asserting agreement on the first t coordinates.
2. Verify the result using a majority of 2(k−j)+1 identical checks. For a proposed coordinate, check whether that coordinate disagrees; for the sentinel, check full agreement. A verified real disagreement is flipped. A verified sentinel terminates. After a rejected result, do not change the word.

Every nonterminating round either corrects a genuine error left over from the initial r reads or detects that the round's ordered search contained at least one lie. Indeed a wrong proposed coordinate (even if some other coordinate disagrees), or a rejected sentinel, cannot be produced by an entirely honest comparison search. A verified real disagreement need not be the leftmost one; any correction makes progress. Since the search and check transcripts of different rounds are disjoint, the two types pay against disjoint charges: corrected initial errors and detected later lies. After j completed nonterminating rounds there can be at most k−j new lies; hence every majority above is valid by induction. Moreover the sum of the still-uncorrected errors and the as-yet-unspent future lie budget is at most k−j. After k rounds no error is possible, even if no sentinel was accepted. The majority counts sum to k(k+2). Flagged erasures can just be retried.

For the lower bound a padded binary transcript of length Q must accommodate 2^r Σ_(i≤k) binom(Q,i) distinct outcomes: one transcript per set of flipped reply times for each truth, with disjoint transcripts for different truths. Taking logs and using Q≥r gives the stated fixed-k asymptotic lower bound. For k=1 use the [exact sphere-bound strategy](kaczynski_pascal_fixed_bank_and_exact_physical_one_lie_20261212.md) instead of this simpler fixed-k decoder.

The same proof works whenever the legal queries include coordinates and arbitrary prefix agreement with a tentative word, regardless of the physical encoding. The verification probes are therefore strictly fewer types than all subcube queries.
