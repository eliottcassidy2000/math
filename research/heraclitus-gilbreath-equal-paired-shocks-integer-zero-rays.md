# Two arbitrarily large equal shocks can preserve a Gilbreath zero window exactly

Start from the [verified single-shock prime windows](https://github.com/eliottcassidy2000/abstract-structures/blob/3b8038403abc31b0f8fdb2808aeb7315c347bcdb/concepts/exact-vs-noisy-traces/gilbreath-prime-window-single-gap-shock-threshold.md). They contain 136 consecutive primes, hence 135 full gaps at prime-row depth 1. Increase two of the original full gaps by the same T≥0; permitted residue-preserving shocks have T divisible by four. Fold 127 more times, so the final eight cells are at prime-row depth 128. The base tapes are prime tapes; the perturbed tapes are not asserted to be.

## General slope law, including genuinely weighted perturbations

For an integer base tape g and any fixed integer direction v on its gaps, write each eventual cell as aT+b. At an absolute-difference gate with differences α=a_left−a_right and β=b_left−b_right, the new pair is (0,|β|) when α=0 and (|α|,sign(α)β) otherwise. In the latter case require T≥−β/α, and keep the largest such requirement across ancestors and the whole triangle. For real T its positive maximum is the least common whole-triangle onset: below a maximizing threshold, if all cells matched their affine records, the maximizing gate would take the opposite sign from that record. For integer T round the threshold up. A final-row-only onset can be smaller.

Thus the eventual slopes are the ordinary iterated absolute differences of v itself. For a binary v these equal the Pascal or Rule 90 XOR values. At depth 2^r−1 every binomial coefficient of that row is odd, and the window slope is the XOR over its entire ancestor interval. In this test the eight ancestor intervals contain the entire allowed middle [8,126]. As a consequence **every even number of equal middle shocks has zero final slope on every output**, whereas an odd number has slope one on every output. Zero slope here means eventual constancy; it does not force the constant to be zero or imply stability before onset. Unequal integral weights instead give the integer absolute-difference slope law: if their sum on an ancestor interval is odd, the slope is odd and cannot vanish there.

## Exact constants, and two all-size zero rays

For each starting prime I checked all binom(119,2)=7021 unordered middle pairs. The number of pairs by number of nonzero entries in the eventual, constant eight-cell output (columns 0 through 8) was:
```
62,312,617:   83   38  202   35  220   60  103  150  6130
71,475,221:  120   60  152   41  194   40   97  135  6182
```
For every pair, the affine evaluator's entire final row was compared against direct folding at its certified onset. Among the eventual all-zero pairs, the smallest **whole-triangle** thresholds are 92 and 144 respectively; these are attained only by sites (11,13) and (94,96), with zero-based gap indices.

The two pairs are stronger than just eventual zeros:
- At (11,13), all nonnegative integer T give eight zeros except 89 and 91. Those exceptions give (0,2,0,0,0,0,0,2) and (0,0,2,0,2,0,0,0), respectively. Thus every admissible mod-4-preserving increase leaves the final window zero.
- At (94,96), every nonnegative **integer** T gives eight zeros, whether or not T is divisible by four.

These assertions check every small integer up to the certified thresholds and use the constant law thereafter. The [standalone replay](https://github.com/eliottcassidy2000/math/blob/d7fe776ab3903045e78c119078a7010f05463015/research/code/heraclitus-gilbreath-paired-equal-gap-shocks.cjs) regenerates the prime spans by trial division, the full pair histograms, and both finite prefixes. A lone sufficiently large shock at *either* site would instead drive all eight outputs with eventual slope one. The distinction is genuinely joint: a magnitude bound on separate gaps and the linearized slope each omit information about the integer interactions. No statement about the leading left wall, prime perturbations, or the frequency of zero windows follows.
