# First fractional mixed-sheet cost for every pair of primes

**Theorem.** In the exact common-padding collision model with two sheet primes p<q and normalization H=2pq, the first nonintegral normalized cost is p+q+1/2. Its signed discrepancy is unique up to global sign. There is no separation requirement on p,q; in particular this covers consecutive primes.

This removes the hypothesis q>2p+1 in the [fresh-sheet result](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md), which supplies the extremizing array and the prior separated-pair proof. Use the [bounded-core quotient and exact common-padding norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md).

## Why the larger prime is rigid even when the primes are close

Write K=p+q+1/2<2q. Normalize each prime-free block b by writing its signed weights as b p q times an integral array A. Both axis lines sum to zero; the e-th level of the q-axis has entries divisible by q^(max(e−1,0)), and similarly for p. The norm from the quotient is b/4 times the sum over sites of the maximum of the two incoming-plus-outgoing absolute prefix sums. In particular one can lower-bound by either axis alone or by raw positive mass. Norms add across b.

If the q-axis is binary, the two columns are negatives of each other. On the remaining line the maximum is attained by the p-direction, since |incoming|+|outgoing|≥|entry|. Each absolute interior prefix contributes twice, so the cost is b times an integer. Thus a fractional block must use a high q-level. The slice bound from the quotient makes this impossible for b≥2 (cost ≥2q) or e≥3 (cost ≥q²). Only column A₂ in b=1 remains.

Use the signed **column sum**, not a bound on the number of sites. A₂ has entries divisible by q and total sum zero, hence its absolute mass is a multiple of 2q. The other columns cancel A₂ row by row and have absolute mass at least its mass. Therefore the normalized raw degree of the whole block, which is one fourth of the array's absolute mass, is at least half the absolute mass of A₂. Budget <2q forces the positive mass of A₂ to be exactly q. This is the missing quantization: a three-site vector (q,q,−2q) does not enter at 3q/2, but at 2q or later. A₂ has exactly one +q and one −q, and by p-divisibility they must occupy p-levels 0,1. Orient so A₂=(q,−q,0,…).

## Price and uniqueness of the first crossing

Write A₀ for the first column, so A₁=−A₀−A₂. Summing only the q-prefix costs gives q+||A₀||₁/2. If A₀ has no high p-level then both p-rows are binary and the same one-direction argument gives integer cost. Otherwise the positive mass ||A₀||₁/2 is an integer at least p. Every block cost is a half-integer: both prefix candidates have the parity of the entry at the site, hence their maximum does too, and the entry sum is zero. It follows that any fractional b=1 block costs at least K. At equality, no additional block fits and A₀=(x,y,z,0,…) with |z|=p, x+y=−z, and x,y of the same weak sign. Indeed no entry at exponent ≥3 can fit positive mass p.

Only the middle p-level in columns 0 and 1 can add any cost above the q-direction estimate p+q. In column 0 the competing prefix sums there are |x|+|z| and |y|, giving excess 2|x| in the numerator of the normalized norm. In column 1 they are |q+x|+p and |y|+q. Because |x|≤p<q and p=|x|+|y|, the excess is 2 max(x,0). The middle of column 2 contributes no excess. For all other sites the p-prefix cost is just the weight's absolute value. Thus the extra price is (|x|+max(x,0))/2. It equals 1/2 exactly at x=−1, forcing z=p and y=1−p. The unique footprint at cost K is
```
 -1       1-q       q
 1-p      p+q-1    -q
 p        -p        0
```
It meets both line-sum and divisibility tests, so the common-padding formula makes the cost realizable.

## Integer replay and transfer

For each of the 300 prime pairs below 100, I checked the sitewise maximum directly on all reduced triples x,y,z of positive mass ≤p with z divisible by p and x+y+z=0: 31,060 arrays. The only odd half-unit through K in each oriented check was the displayed footprint. The proof, rather than this check, excludes the other prime-free blocks and larger columns.

Compare the atlas [marked-observer and repair distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) and the archive's [path-weighted versus unweighted tournament deletion deck](https://github.com/eliottcassidy2000/math/blob/eb2ef272f58769e56e46363ae4b3f1c4391fa0e0/01-canon/theorems/THM-4863-path-weighted-deletion-tower-merged-deck-parity-law-and-deck-determines-hamiltonian-path-count-up-to-hamiltonian-cycles.md). In both, the useful invariant uses the weights rather than counting occupied sites. Here it is specifically the positive mass in a balanced divisible column; the tournament deck is not a sheet norm.

For three or more active sheets a high slice itself is multidimensional and mass 3/2 times minimum can become attainable; the two-site argument cannot simply be repeated. The next test is the first cost with odd quarter-unit numerator after subtracting the lifted two-sheet footprints.
