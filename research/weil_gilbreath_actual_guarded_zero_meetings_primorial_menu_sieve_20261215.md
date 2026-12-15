# A primorial menu sieve for actual guarded Gilbreath zero meetings

The [one-flank reflection screen](https://github.com/eliottcassidy2000/math/blob/302ef4cd74a45285036ed60271f512916acb6ee7/research/gilbreath_unique_exit_reflection_primorial_screen_20261215.md) gives a small fraction of allowed *residue classes*. The [joint reflection-budget prime sieve](https://github.com/eliottcassidy2000/math/blob/ec267d3e746b1fdb28364bb3854cdec3e4570946/research/weil_gilbreath_actual_prime_paired_meeting_reflection_budget_sieve_20261215.md) bounds actual panels by pricing the offset menu. Combining them **before** the outer sieve gives the following unconditional improvement, even when the wheel period is much larger than the permitted half-gap interval. No equidistribution of the actual neighboring primes is used.

## Uniform interval count for the left exit

Let Q=2M, M the product of odd primes through y, and fix a unit core class a modulo Q. For an actual consecutive core of odd primes with first prime X₀≡a, write P_-=X₀−2g for its actual left neighbor. Suppose the left collar's strict loss count is even and its output is above the sharp right uniqueness cutoff. A zero meeting forces the right neighbor to be the unique candidate in class a+2g mod Q. All core feed entries are multiples of M; this is the one-flank reflection identity. If both neighbors are prime and exceed y, then
```
gcd(a−2g,M)=gcd(a+2g,M)=1.
```
For an arbitrary interval of B consecutive integer values of g let N₂(B,a,M) count this condition. Choose any subset W of the odd wheel primes. Writing J=|W|, one has the uniform upper bound
```
N₂(B,a,M) ≤ B ∏_(p∈W)(1−2/p) + 3^J−1.
```
Indeed the two forbidden classes for g at p are distinct because a is a unit and p is odd. Inclusion-exclusion on which primes are hit gives exactly 2^j classes for each set of j primes. Each simultaneous class has a count within 1 of its real interval length divided by the CRT modulus. Summing errors over nonempty sets gives 3^J−1, independent of the interval's position, a, and the CRT period. For W the full wheel the same expression bounds absolute deviation from the main term. The one-neighbor-only count has product ∏(1−1/p) and error at most 2^J−1 by the identical argument. This addresses the regime not covered by simply averaging over a full wheel period. Tested 9,315 interval/class/odd-wheel configurations.

## Joint actual-prime upper count

Use L=log X, fixed 0<β<1 and A>0, integers 2≤H≤L^β, Q≤H, 2≤m≤1+floor(H/Q), and 1≤B≤L^A. Count first primes X₀∈[X,2X] of consecutive m-prime cores in prescribed class a mod Q, span ≤H, and actual two exterior half-gaps ≤B. Restrict to the even-left-loss and right-uniqueness regime, and to **zero** meetings. Their number is at most
```
≪ X/Q · binom(floor(H/Q),m−1)
      · min(B, B∏_(p∈W)(1−2/p)+3^|W|−1)
      · [C_(β,A)(m+2) log L log(2H+8B)/L]^(m+2).
```
The implicit constant is uniform in a and W. For all a, multiplying by φ(Q) is valid if no class is specified.

To see this, first choose the ordered interior offsets (integers of step Q). For each candidate g the core and both feed lists are fixed. Enforce even loss and right uniqueness by discarding failures. Then the exact zero-meeting equation specifies **one** right offset, so discard it if the implied physical right half-gap exceeds B. Before testing primality keep only the displayed two-neighbor wheel condition in g. The resulting menu is independent of X₀ inside the chosen class. On every surviving entry use the joint sieve over the m+2 distinct high-prime forms in the cited reflection-budget bound: they have diameter ≤H+4B, and the sieve uses only primes above that diameter and Q, preserving the factor 1/Q. Requiring the two exterior primes to be the true nearest ones only decreases the count. Counting listed forms that happen to admit intervening primes is valid for this upper bound; it is not an argument about the distribution of the dynamically selected true predecessor.

If B≥L^ε for fixed ε>0 and y grows, the **entire** wheel can be kept. Indeed Q≤H gives y=O(log L) by the prime number theorem, and 3^π(y)=L^o(1) is negligible compared with B/(log y)^2. Mertens' product and ∏_{odd p}(1−1/(p−1)^2)>0 give ∏(1−2/p)≍1/(log y)^2. Thus the reflected menu shrinks by log y relative to the one-neighbor-prime wheel menu, and by (log y)^2 relative to omitting both wheel filters, even if B≪Q. In smaller B one can keep a subwheel up to min(y,c log B loglog B) with c a small absolute constant; the error is then O(B^(1/2)) for large B after decreasing c. In each case a menu saving is **not** a ratio to an unconditional lower bound for actual eligible cores. In particular this does not prove that few of the actual guarded neighbors lie in the allowed classes conditional on the same core.

Archive trail: [short congruent core counting](https://github.com/eliottcassidy2000/abstract-structures/blob/dc53f2f5247695f2069fbbaa43e89d1abb79563b/abstract-concepts/gilbreath-short-congruent-prime-cores-uniform-sieve-upper-tail.md), [ordered exit and exact survival](https://github.com/eliottcassidy2000/math/blob/acb8b6944fa6e189c53f21b179f3dd4337ae7d1c/research/gilbreath_actual_prime_exit_quotient_and_exact_survival_20261215.md), and [hot neighbors of an actual multimodulus panel](https://github.com/eliottcassidy2000/math/blob/9a77f5fb9c3fe6eb2a79ae482d78298d21e5ea5b/research/gilbreath_multimodulus_cold_regions_with_hot_neighbors_20261215.md). The [actual fixed-target partitioned construction](https://github.com/eliottcassidy2000/math/blob/758171b5fb0a66f3a21a9d0005bf392463533d55/research/gilbreath_one_actual_reflection_partition_sieve_nine_blocks_20261215.md) proves existence of actual nonzero meetings, not a lower count that can be substituted here. Neither result reaches the prime-2 wall.
