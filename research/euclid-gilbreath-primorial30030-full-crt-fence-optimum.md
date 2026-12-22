# The cheapest full compositeness fence at the 30030 wheel

We extend [Nemenyi's full-fence cutoffs](https://github.com/eliottcassidy2000/abstract-structures/blob/a565f6230f98871d4c0ca52d723488816a0f0f50/abstract-concepts/gilbreath-actual-prime-shared-wheel-full-fence-cutoffs.md) to all sixteen viable common phases of the [12/18 three-switch template](https://github.com/eliottcassidy2000/math/blob/f3e47ad536d27e457473f545139ced7663b0f8a0/research/euclid-gilbreath-actual-prime-collisions-mod30030.md). The outer phase is fixed for the whole cube. At each unused prime one residue is allowed per mask; these auxiliary residues may vary by mask. The objective is to cover every unkept site, not just the three switched midpoints.

**The unique best common phase is 8999 mod 30,030.** Its full-fence cap is **47**, for every mask. At actual-cube phase **11,309** the wheel leaves only **12** holes, one fewer than at 8999, but masks 4 and 6 force cap **53**. The other known actual-cube phases **14,389** and **16,391** cost 53 and 59 respectively. Thus the fewest holes need not mean the smallest guarding primes, and the cheapest CRT phase need not have supplied an observed actual cube. CRT compositeness of omitted sites does not certify primality of the marked sites.

|phase|holes|exact caps, mask 0 through 7|
|---:|---:|:---|
|991|14|53, 47, 53, 47, 59, 53, 59, 53|
|3301|15|53, 53, 47, 47, 59, 59, 53, 53|
|4379|13|47, 47, 53, 53, 53, 53, 53, 53|
|6689|13|53, 53, 53, 53, 53, 53, 53, 53|
|8999|13|47, 47, 47, 47, 47, 47, 47, 47|
|11309|12|47, 43, 47, 43, 53, 47, 53, 47|
|14389|14|53, 53, 53, 53, 53, 53, 53, 53|
|16391|15|53, 59, 53, 53, 53, 59, 53, 53|
|16699|13|53, 53, 53, 53, 53, 53, 53, 53|
|18701|15|53, 59, 59, 59, 59, 59, 59, 59|
|19009|14|53, 53, 53, 53, 53, 53, 53, 53|
|21011|14|47, 53, 47, 47, 47, 53, 47, 47|
|21319|14|53, 53, 53, 53, 53, 53, 53, 53|
|23321|15|53, 53, 53, 53, 59, 53, 53, 53|
|26401|15|53, 53, 47, 47, 59, 59, 53, 53|
|28711|14|53, 53, 47, 47, 59, 59, 53, 53|

## Replay

Use the function cover(w,M,r,pCap) in the linked full-fence proof. The locally viable list is obtained by requiring coprimality of all eleven possibly kept sites with the wheel. For each row and mask in the table, assert cover at the shown cap and noncover at one less. To accelerate unsuccessful branches, for each unused prime sum its largest single-residue overlap with the remaining holes. If that sum is less than the number of holes, branch failure is certain. Memoize failed pairs (remaining holes, used prime set). This is valid because occupied guards can have no effect on the remaining holes beyond the covered-site mask already removed.

The following are primal upper certificates for phase 8999. An entry p:r means that the guard prime eats offsets congruent to r, so impose start = −r mod p. The fixed base wheel is imposed independently.
- 0: 19:8, 17:14, 31:13, 23:2, 29:20, 41:33, 37:18, 43:7, 47:21.
- 1: 19:8, 17:7, 37:14, 41:3, 23:2, 31:12, 29:20, 43:7, 47:21.
- 2: 31:14, 41:2, 19:6, 17:8, 23:5, 37:18, 29:20, 43:7, 47:21.
- 3: 31:14, 41:2, 37:7, 23:22, 17:8, 19:12, 29:20, 43:31, 47:45.
- 4: 19:8, 31:13, 17:3, 23:2, 41:33, 29:14, 37:18, 43:7, 47:21.
- 5: 19:8, 37:7, 17:3, 41:10, 23:2, 31:12, 29:14, 43:7, 47:21.
- 6: 41:2, 29:14, 19:6, 23:5, 17:8, 37:18, 31:20, 43:7, 47:21.
- 7: 41:2, 29:14, 19:16, 37:7, 17:8, 31:12, 23:20, 43:7, 47:21.

Known actual cubes: [phase 11309](https://github.com/eliottcassidy2000/math/blob/12a803262bb45bd2630b7b0cb4cd7ef0182e2b36/research/erdos-gilbreath-full-actual-three-switch-cube-common-mod30030.md), [phase 14389](https://github.com/eliottcassidy2000/math/blob/2117e46993aaa0318d2c15e7977aeae97cca2ee2/research/hadamard-gilbreath-two-full-consecutive-prime-cubes-mod30030.md), and [phase 16391](https://github.com/eliottcassidy2000/math/blob/1e22a1df4d59ee21d531ddc0bdd0edb6d84916d2/research/cauchy-gilbreath-actual-prime-switch-cube-common-mod30030.md). A useful follow-up is an actual prime search in the cheapest shared phase, without assuming that the synthetic CRT class must be used by the actual witnesses.

## Actual-prime follow-up at the cheapest phase

The focused sieve in phase 8999, through starts of 160 billion (using 1≤k<floor(160000000000/30030), n=8999+30030k), found three masks, trial-dividing every site in their windows: mask 1 at 4,919,493,569; mask 5 at 89,734,483,829; mask 7 at 146,935,507,709. The first two differ only in the third switch and their apexes are opposite. This is neither a complete cube nor an exclusion beyond the stated search. The search did not require the cap-47 guard class: it's about the common wheel phase, not simultaneous adherence to a particular auxiliary fence.
