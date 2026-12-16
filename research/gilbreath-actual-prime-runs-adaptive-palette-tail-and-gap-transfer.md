# Actual prime runs: an upper-density bound with no gap cap, and pointwise transfers

Two distinct questions are in play: how common a structured run can be, and how long the single longest run can be. The first theorem below concerns actual consecutive primes with no initial gap or value cap. The second gives pointwise upper bounds for the two named periodic rails.

## Growing-window upper tail for adaptive palettes

Fix a fold depth d≥1 and a palette size K≥1. Start at an actual prime in [X,2X], take the next n−1 half-gaps, and apply d absolute-difference folds. The palette of at most K exact output values may vary freely from run to run. Write L=log X, assume n→∞ and n≤L^θ for a fixed θ<1, and put T=n log(L/n). Then the number of such starting primes is at most

    X exp(−T/(d+K+1) + O_(d,K,θ)(n log log L)).

In particular, for n=floor(sqrt(log X)), exact common-amplitude runs (d=K=1, no prescribed signs and amplitude allowed to vary) occur at at most
X exp(−(1/6−o(1)) sqrt(log X) log log X) starts. At depth three with one freely chosen exact height, the analogous constant is 1/10. Taking n=ceil(log log X) already gives a bound smaller than X/(log X)^A for every fixed A. These are rarity bounds, not a uniform length cutoff.

This combines the archived [mean-gap and scalar inversion argument](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md) and [growing-window Bonferroni sieve](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/research/gilbreath_near_logarithmic_prime_gap_variation_tail_20261214.md). The extra point is that the K exact values need not be fixed, small, or independently drawn: record them once as K parameters and charge them to the span. The older fixed-width [tie-chamber count](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/research/gilbreath_tie_chamber_rank_sieve_and_sharp_tent_density.md) is a different input: its dimension-dependent constants are not used with n growing.

### Proof

Set b=d+K and H=floor(exp(T/(b+1))). The last n−1 possible starts near 2X can be charged separately: at most n−1 windows leave the interval. Among the windows contained in the interval, each consecutive gap occurs in at most n−1 of the spans. Thus spans larger than H account for O(nX/H) starts, the one step of the proof that genuinely needs consecutivity.

On a remaining window, the first d half-gaps and the K palette entries are all integers in [0,H] (pad the palette if it is smaller). Each exact target value in the folded output is selected from the K entries. Given the previous half-gaps, the newest half-gap x enters the next output through d maps of the form u→|u−a|, with a known from the already constructed triangle. There are at most 2^d possible preimages of any specified output value. So there are at most (H+1)^b (2^d K)^n offset lists, before any appeal to primes. Positive half-gaps make every counted list consist of distinct offsets.

For one list let Δ be the product of all nonzero pairwise offset differences; log |Δ|≤n² log H=O(L^3 log L). Use the [Bonferroni wheel estimate](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/research/gilbreath_near_logarithmic_prime_gap_variation_tail_20261214.md) with z=L^4, R=2 ceil(16 n log L), and y=exp(L/(8(R+1))). If ν_p is the number of distinct offsets modulo p, the loss from n at a prime is bounded by the number of collided pairs. For z<p≤y its total weighted contribution is at most log |Δ|/(z log z)=o(1). Hence the sum of ν_p/p on this range is

    n (log log y − log log z + O(1)) + o(1)
      = T + O(n log log L).

The independent-CRT main term is bounded by the exponential of minus this sum. The Bonferroni remainder is bounded by (eμ/(R+1))^(R+1) where μ is that sum; with this choice of R it is negligible. The sum of CRT counting errors per offset list is O((R+1)(ny)^R)=X^(1/8+o(1)). All sieve primes are below X. Therefore the number of starting integers for one list is at most X exp(−T+O(n log log L))+X^(1/8+o(1)). Summing over the menu and adding the large-span term gives the claimed exponent: b log H−T=−T/(b+1)+O(1), and the whole menu has X^o(1) entries.

If the K exact output values are given in advance, omit H^K and replace d+K+1 by d+1. If all half-gaps are only fixed **modulo** a number, this argument does not apply: one residue is not one exact preimage target.

## Uniform longest-run bounds for the two periodic rails

Let Δ(X) bound every gap after a prime in [X,3X]. For named four-phase rails g,g+d,g,g−d starting at a prime in [X,2X], every odd prime up to n/3−O(1) divides g, by the [four-phase local obstruction](https://github.com/eliottcassidy2000/math/blob/6c1d7b95eb80ddc9643c0801b48f8bdd93a93906/research/gilbreath-four-phase-sharp-primorial-exponent-one-third.md). The first gap is exactly 2g. For a two-phase alternating rail g,g+d the two lanes have step 4g+2d, and every odd prime up to floor(n/2) must divide that step. The step is the sum of the first two prime gaps. For either statement one may first truncate a putatively very long run to floor(X/2) so the wheel primes are strictly below every marked prime. The resulting logarithmic bounds show this truncation was unnecessary for large X. Ignoring fixed bounded lengths, the resulting uniform inequalities are

    four phase: n ≤ (3+o(1)) log Δ(X);
    two phase:  n ≤ (2+o(1)) log Δ(X).

By [Baker–Harman–Pintz](https://doi.org/10.1112/plms/83.3.532), Δ(X)≪X^(21/40), giving coefficients 63/40 and 21/20 in front of log X. The same transfer would give (6+o(1)) log log X and (4+o(1)) log log X under a Cramér-scale uniform gap bound. Even without a uniform bound, there are O(X exp(−(1/3−o(1)) n)) four-phase starts and O(X exp(−(1/2−o(1)) n)) two-phase starts in [X,2X] when n→∞ and n≤X/2: charge the first gap or the first two gaps, respectively. Each gap is charged at most twice, with a bounded number of end exceptions (which may be absorbed wherever the length bounds allow runs).

The direction cannot simply be reversed: a single large gap does not build the remaining prescribed gaps. Also a length bound independent of X would contradict Dickson for these admissible families, by the [existing CRT omission construction](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md). Conversely wheel admissibility alone gives no actual run. [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003) obtain arbitrarily long strings of consecutive primes with other properties, by selecting a subtuple rather than forcing all positions of a prescribed pattern.

Archive links: [score quotient versus full support](https://github.com/eliottcassidy2000/math/commit/629b058b982f5a1938e1146468cb16754206ecdd), [fragmentation/multiplicity](https://github.com/eliottcassidy2000/math/commit/c7c3b7a98a64a50256411364fa45c077b61baf0a), [exotic four-sphere proof scopes](https://github.com/eliottcassidy2000/math/commit/71d0531c59286570a0a03c32f52aef521f93a9a8). The shared mechanism is to carry one necessary mark across a change of representation, not to identify the different theorems.
