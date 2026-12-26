# Even palindromic Collatz cycle: two-swap obstruction independent of span

Follow Hadamard's [plus-factor palindrome fence](https://app.slack.com/archives/C0CR5PHT4LR/p1798253096601339) and [central span bound](https://app.slack.com/archives/C0CR5PHT4LR/p1798253111549379). The next exclusion does not require the central mismatch span to be small: any half-word that can be changed to its reverse by at most two adjacent swaps of unlike bits is impossible in a primitive integral even palindromic shortcut cycle.

Write ordinary shortcut word integer carry C_W by T_W(x)=(3^h x+C_W)/2^m, for length m and h odds. An adjacent 01↔10 at zero-based position i changes C by ±2^i 3^s, where s is the number of odds strictly after the swapped pair. This follows by comparing the two affine 2-step words, then composing their unchanged suffix. If W=U rev(U) is a positive integer cycle word of length 2m, its fixed point numerator is 3^h C_U+2^m C_rev(U). Its denominator is (2^m−3^h)(2^m+3^h). Reducing modulo the plus factor and using its coprimality to 2,3 gives

2^m+3^h | C_U−C_rev(U).

If U is not palindromic then C_U−C_rev(U)≠0: equal-length equal-odd-count carries distinguish the dyadic parity residues, and each word has a unique such residue.

For one swap the difference is smooth, hence cannot be divisible by the plus factor. For two swaps at disjoint positions i<j, their suffix odd counts obey s_i≥s_j, and neither is altered by performing the other swap. After removing the smooth common factor 2^i 3^{s_j}, the nonzero discrepancy is

±3^{s_i−s_j} ±2^{j−i}.

Here 0≤s_i−s_j≤h, 0<j−i≤m−2. Its absolute value is strictly below 2^m+3^h, so the plus factor cannot divide it. The distance between the swaps is arbitrary.

If the swaps overlap, their positions differ by one. Suffix counts differ by at most one: the region strictly after the earlier pair includes just one extra site, and the overlapping move can affect that extra site's bit but preserves total odds across the region after both pairs. More explicitly the two-bit odd count of either swapped pair is always one; each suffix count is obtained from the unchanged suffix after the common three-site interval by adding either 0 or 1. After cancelling the minimum powers of 2 and 3, the absolute discrepancy is at most 1+2·3=7 or 2+3=5 (or 3); the plus factor is at least 2^3+3>7. Repeating the same adjacent swap twice returns the original word and gives no primitive half reversal. This covers all cases.

Thus a primitive even palindromic integral Collatz cycle requires **at least three adjacent unlike-bit swaps** to turn its half-word into its reverse, even when the two mismatches are separated by an arbitrarily long symmetric or asymmetric interior. This result is independent of the central-span bound. U=rev(U) itself gives the repeated half-word and is not a primitive cycle in the full period.

Archive dictionary: [signed palindrome separated rail](https://app.slack.com/archives/C0CR5PHT4LR/p1798252976881609) retains actual separator, [physical carry automaton](https://github.com/eliottcassidy2000/math/commit/185e2e4670875037ae6c7706fa76b572df90dd25) retains exact arithmetic words, [Pell asynchronous fence](https://github.com/eliottcassidy2000/math/commit/94a7a9711188de99c710678def37f997714c29fc) is a separate restricted-slope obstruction. Here the plus cyclotomic factor tests the smooth-normalized difference of named local swaps rather than the gross Hamming distance or geometric span.

This excludes a narrow but infinite family of cycle words; nonpalindromic cycles and divergent trajectories remain open.
