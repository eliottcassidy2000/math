# An exact-rank extension by one dimension at no prime-pair cost

Fix a parity-crossing low-bit XOR kernel U of rank k with every word <2^b. There are arbitrarily large dyadic widths q=2^n at which U extends to **exact rank k+1** without creating a single additional unordered prime-sum pair. The extension also adds only O(1) actual A203069 successor steps. This complements the [literal rank-cap frontier](https://github.com/eliottcassidy2000/math/commit/f441eb380fd0256fa7130502c1ac2388ce8d22ca). It does not assert free padding by more than one dimension or at every width.

Use one new even generator e=2^n−2^b, with all high bits set and all old bits zero. The additional odd words are d=e+a for a∈U odd. For such a word, no high bit is free in an endpoint sum. The full possible sum set for that word is

    2^n+C,  C=a+2−2^b+2s,
    s a submask of (2^b−1) XOR a.

The finite set of offsets C is independent of n, and all its members are odd. Fix n₀>b so every 2^n₀+C is positive and greater than one. For each C select one odd prime divisor p_C of that value, which is possible even if that value is prime. Let L be the least common multiple of the orders of 2 modulo the p_C. Along n≡n₀ (mod L) all the selected divisors still divide their original rows. They are proper for all sufficiently large n. Hence every new odd word has *zero* prime-sum records and therefore *zero* unordered prime-sum repair pairs, regardless of how many repetitions a record would have supported.

In natural label order every new word has its highest bit set at n−1, so actual successor pairs in those words must straddle the midpoint of the labels. Bounded greedy jumps give O(1) opportunities. The same argument works for bounded jumps in the order restricted to the first q labels. The original low-bit kernel retains its exact asymptotic coefficients. In particular, if the rank-cap optimum uses k independent carry prefixes, requiring exact rank k+1 (along a subsequence) cannot increase the prime-pair price.
