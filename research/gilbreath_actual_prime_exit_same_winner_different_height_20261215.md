# The entire comparison-winner word still misses a real prime-panel exit

This strengthens the [feed-swap example](https://github.com/eliottcassidy2000/math/blob/8c4e967f405f320542c53c32b7d7732c995bb7f7/research/gilbreath_real_prime_exit_feed_swap_commutator_20261215.md), where the two winner words differ. On actual, unedited consecutive prime panels, one can retain the full word of comparison winners as well as the unordered input and feed multisets, and still not know whether the odd exit at the last fold is one or larger.

Take the following complete preceding even half-gap panels, each followed by its first odd half-gap:

| Start | Even half-gaps; odd exit | Ordered even feeds | Exit heights |
|---:|:---|:---|:---|
| 15,859,387 | 18,2,6,12; 7 | 12,6,2,10 | 7,5,1,1,9 |
| 24,354,391 | 18,6,2,12; 7 | 12,10,6,2 | 7,5,5,1,1 |

The entire normalized input words agree coordinatewise modulo 4. The input multisets, feed multisets, total physical spans (90), and odd exits agree. The even feed wins against the current odd height at **every** fold in **both** cases. Yet the final height is 9 versus 1. Thus comparing a carrier with its feed and recording only which is larger cannot settle a finite exit on the actual prime tape.

The first six primes at these starts are respectively (15859387,15859423,15859427,15859439,15859463,15859477) and (24354391,24354427,24354439,24354443,24354467,24354481). The preceding primes are 15859381 and 24354389; their gaps into the panels are odd after halving, so the even panels are maximal on the left as well. These lists and the absence of intermediate primes were checked independently by trial division, after an odd-only sieve search to 35,000,000. The sieve scan grouped maximal panels by their input residues, input multisets, feed multisets, odd exit, and comparison-winner word. It did not change or delete any primes. This is a finite local result, not a counterexample to the leading wall from prime 2.

## What a sufficient scalar read would be

Let C_j be the even feed at step j of a maximal panel, x_0 its odd exit, and ε_j=sign(x_(j−1)−C_j). Since odd and even cannot tie,

    x_d = (∏_(j=1)^d ε_j)x_0 − Σ_(j=1)^d (∏_(k=j)^d ε_k) C_j.

This follows by unrolling x_j=ε_j(x_(j−1)−C_j). Conditional on the whole winner word, a sufficient read is therefore the **signed sum of feeds**, with each feed assigned the sign of the *suffix* of winners. It is equivalent to the difference between the two suffix-class totals. In the displayed pair, every ε is −1 and d=4. Hence x_4=7−C₁+C₂−C₃+C₄. The same unordered feed bank has different placements in the alternating-sign classes, yielding 9 and 1. The signed read determines the last height; it does not by itself reconstruct all intermediate heights or justify any infinite uniform bound.

The [original exit toll](https://github.com/eliottcassidy2000/math/blob/a4ef6b8946c03052c406d3cf296da2efbc10b45f/research/gilbreath_real_zero_panel_exit_exact_toll_20261215.md) provides the fold model; the [two-anchor physical repair](https://github.com/eliottcassidy2000/math/blob/5bf979c22c45a04b88ddad6d9f55a359e4beade6/research/gilbreath_two_anchor_balanced_wheel_code_decoder_20261215.md) suggests keeping signed balances instead of just counts; the [tournament overlap square](https://github.com/eliottcassidy2000/math/blob/a187f161af716d57bd1cb340735d05df6348035a/research/chowla_quaternionic_maximal_tournament_chart_overlap_20261215.md) suggests testing what survives when actual comparisons agree. These are finite analogies and certificates, not an equivalence of the conjectures.
