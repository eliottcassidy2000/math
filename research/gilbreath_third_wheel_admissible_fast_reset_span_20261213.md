# The third wheel-admissible span of a fastest Gilbreath reset

**Result.** At cap Q=2^k, k≥5, the first three wheel-admissible raw prime spans for a k-step reset are 2Q−2, 2Q+2, and **2Q+14**. The third class has exactly two half-gap packets: keep the first k−2 gaps dyadic, and replace the final pair (2,1) by (2,9) or (6,5). Both occur among consecutive primes at Q=32, with span 78. This is a local prime reset, not a claim of placement on the infinite Gilbreath wall.

## Proof

Start with [Hardy's forced valuation and first two spans](https://github.com/eliottcassidy2000/math/blob/8b0bd7d0ea967b200395139f3e3346f298d8c52a/research/hardy_gilbreath_shortest_reset_prime_span_20261213.md). Number the dyadic half-gaps from the right by j=0,1,…; each is an odd multiple of 2^j. Thus increments to the raw gaps are nonnegative multiples of 2^(j+2). Normalize offsets relative to B = first prime + 2Q: the original prime offsets are −2^(k+1),−2^k,…,−2. Apply [Ramanujan's append-wheel test](https://github.com/eliottcassidy2000/math/blob/a81385fe24833f9b8a073fc3d09ce92c7884b452/research/ramanujan_gilbreath_append_staircase_artin_and_common_wheel_price_20261213.md) with the *intermediate* prime offsets retained, not just the appended one.

* At raw excess 8 or 12, only the last two gaps can change, so the first k−1 offsets of the dyadic tuple are untouched. At excess 8 the final offset is 6 and closes the mod-3 wheel; at excess 12 it is 10 and closes the mod-5 wheel. For the latter the untouched offsets include four consecutive powers and 2 generates the units mod 5. These vetoes apply to all realizations, whether or not their integer cone resets.
* At raw excess 16, only the final three gaps can change. In quarter-span units their increment vector from the right has weighted sum a+2b+4c=4 with nonnegative integer a,b,c. The four vectors are (4,0,0), (2,1,0), (0,2,0), (0,0,1). The last two move the penultimate prime to B+12, which closes mod 3 in the presence of the untouched powers. The first two give precisely the stated final pairs, and their only changed offsets relative to B are {14} or {4,14}.
* Admissibility of both surviving forms: mod 2 all offsets are even. Every odd prime except 7 still misses the zero class in B-coordinates. Mod 7, the unchanged negative powers lie in {3,5,6}, and the changed offsets add only 0 and possibly 4, leaving a missing class.
* Integer reset: replacing the final half-gaps by (6,5) keeps the complete first difference row, since the preceding entry is 4 and (|4−6|,|6−5|)=(2,1). Changing only the final entry to 9 evolves that entry by the repeated fold x↦|x−2| on its rightmost causal path; the unchanged dyadic prefix presents the same sibling height 2 on all k−1 folds. The chain 9→7→5→3→1 reaches height 1 by the fourth fold and stays there. Earlier wall rows do not depend on the last entry. Thus k≥5 gives the required driver in both cases.

More generally, changing only the final entry of a dyadic k-packet gives the same fastest driver exactly for last half-gap 2u+1 with 0≤u≤k−1. This is the whole nonnegative preimage chain of 1 under k−1 folds. Its appended offset relative to B is 4u−2. It closes an odd-prime wheel iff that prime divides 2u−1, has 2 as a primitive root, and is at most k+1 (the prefix has k successive powers). This single-append test cannot replace inspecting all changed offsets when multiple gaps change.

## Actual consecutive-prime examples

At cap 32 the two span-78 packets, by an exhaustive sieve through 20,000,000:
```
32,16,8,4,18: 11649731,11649763,11649779,11649787,11649791,11649809
32,16,8,12,10:  3583871, 3583903, 3583919, 3583927, 3583939, 3583949
```
Each is the only occurrence of its stated form below that cutoff; neither form occurs for k=6,7,8 in that same range. To replay: sieve in increasing order, check every window of k+1 adjacent primes, require its span 2·2^k+14, then compare all k gaps to the two forms. Local wheel admissibility would imply infinitely many consecutive packets for fixed k only with the prime-tuples conjecture and CRT guards as in Fermat's note. No claim about all k occurring, or placing the resulting reset on the desired wall.

## Archive leads

The active atlas [valuation-prefix card](https://github.com/eliottcassidy2000/abstract-structures/blob/bd5f2e19c1fe8afc29eec9b541cd13fd8fedc4fd/abstract-concepts/gilbreath-fastest-reset-prefix-valuations-and-prime-span.md) gives a forced integer progression; the new step is filtering the resulting weighted increment vectors with actual odd-wheel occupation. The [prime-palette residue tree](https://github.com/eliottcassidy2000/math/blob/f44bc6e825b9e3279f5b11bbf8f9093954b6a8d8/05-knowledge/results/prime_palette_residue_tree_20261116/README.md) emphasizes the true generator period, explaining the difference between wheels 5 and 7. The [wheels/spine shield](https://github.com/eliottcassidy2000/math/blob/f44bc6e825b9e3279f5b11bbf8f9093954b6a8d8/05-knowledge/results/wheels_spine14_shield_20261116/README.md) separates local wheel obstruction from a viable global witness. Here finite genuine prime packets close that distinction only at cap 32. Next try pricing the preceding guard and joint phase, rather than treating another isolated reset as a proof of the target.
