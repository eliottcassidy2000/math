# Exact five-symbol maximum under the mod-3 wheel

This closes [Riemann's five-symbol wheel3 bound](https://github.com/eliottcassidy2000/math/blob/c02cb195fe53fdde2c8c3c190a16df15c6603422/research/riemann-gilbreath-five-symbol-wheel3-exit-fibers.md), using the [all-length unrestricted theorem](https://github.com/eliottcassidy2000/math/blob/4b1a73ebbcd496ec4f92d155b8f0f641c8af1280/research/shannon-gilbreath-five-symbol-exit-fiber-global-central-trinomial-theorem.md).

Let n=m+1≥4, fix an initial point residue nonzero modulo3, and require every endpoint of the positive half-gap word in {1,...,5} to have nonzero residue mod3. Allow either initial nonzero residue in choosing an extremizer (or fix either, then reflect the construction). The complete exit register T and pinned total S have **maximum fiber exactly 3·2^(m−3)**. This is different from the unrestricted central-trinomial half and proves optimality, not just a particular register's count.

## Wheel choices and the span

An odd gap is 3 (holds the point's mod3 residue) or exactly one of 1,5 (switches between the two nonzero residues). An even gap is exactly one of 2,4, forced and switches. The sign of the deviation from the reference gap3 on switch steps alternates: on an odd switch it is ±2; on an even switch it is ±1, with the same sign. This follows directly from the two residue states since physical point increment is twice the half-gap.

The exit list fixes all gap parities, and its first symbol fixes the first gap itself. Once this gap is fixed, each remaining odd site contributes one binary hold/switch choice and every even site is forced. Assume m≥3.

## Upper bound

1. **At least two even tail sites:** there are at most 2^(m−2) legal paths, even before pinning the sum or exits.

2. **Exactly one even tail site which is not last:** fix all hold/switch choices before the even site. The deviation of the final sum from 3m is determined by the parity of switches after it and the fixed preceding count. Changing that final parity changes the sum by 2. Because at least one odd tail site is after it, each fixed prior choice contributes at most half of its suffix choices at a pinned sum. Total at most 2^(m−2).

   In detail, if α is the sign of the first switch, and a,b are the parities of the odd switches before and after the unique even switch, the tail deviation is α(2·((a+1+b) mod2)−(−1)^a). With a fixed, the two b values give distinct numbers.

3. **All odd tail sites, or unique even site last:** the first two tail choices are both odd. Given the first gap w₀ and its ending residue, the permitted first odd gap pair is {1,3} or {3,5}. Their distances to w₀ coincide only if w₀ is their midpoint, respectively 2 or4. Otherwise T fixes the first tail choice. In the aligned midpoint case, by reflection it is w₀=2 with allowed first choice {1,3}. The four choices of first two tail gaps are (1,3),(1,5),(3,1),(3,3); their second tail exits are respectively 1,3,1,1. Thus no fixed register can retain more than three of these four first-two-choice paths. If only the last tail gap is even, the other m−3 odd sites are unrestricted for an upper bound, giving at most 3·2^(m−3). If all m tail sites are odd, the pinned total fixes the parity of their switch count. Among the remaining m−2 choices precisely half have that parity, so again at most 3·2^(m−3). A forced first choice does no better.

## Attainment

Choose w₀=2 or4 and the initial residue so that the first allowed odd choices are the two values straddling w₀ (e.g. first gap2 from residue1 leaves residue2, whose legal odd gaps are 1 and3). On the all-odd tail, the special register T=(2,1,...,1) has the unrestricted normalized condition "zero prefix, then first1, then free ternary suffix". The wheel makes the switch values 1 and5 alternate. So exactly the initial switch-switch path among the first two choices is forbidden; every other first-two choice produces a 3 at or before the second tail site and every later legal choice is free. A pinned span then chooses switch parity, leaving exactly 3·2^(m−3) words for either of the two parity classes. For every fixed initial nonzero residue a reflection of this construction realizes the same count. Thus the upper bound is attained.

At n=1,2,3 the respective maximum is1,1,2 (for n=3 choose aligned first gap and the appropriate two odd choices, e.g. 1,3 vs3,1). At n=4,... the formula begins3,6,12,24,... . This theorem is a wheel-admissible integer-word count, not a consecutive-prime count. It is the exact loss of exponential capacity under the smallest nontrivial arithmetic guard: before the wheel, the ternary tail contributes central coefficient growth base3; after it, a two-state switching rail contributes base2 with a fixed initial 3-of-4 factor.
