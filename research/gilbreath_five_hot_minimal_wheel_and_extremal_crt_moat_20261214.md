# A seven-prime five-hot wheel and a CRT moat between extremal triangles

## 1. Maximum digit six and up to five hot sites

[Hadamard's sharp cutoff](https://github.com/eliottcassidy2000/math/commit/451bb170b6f4224664d5c9f354652625b47deaf1) is depth 38, and his sole-exhaustion witness at 19 makes that prime mandatory. The full answer is that **exactly 3,5,7,11,13,17,19 are necessary**, and those seven suffice without 23. Thus all arbitrary sufficient wheels for this cutoff are supersets of those seven. This closes the swap question at quota five: allowing four hot gaps admits a 17/23 exchange, but allowing the fifth removes that trade at the respective first binary depth.

Exact 39-digit witnesses, each apex 2 and exhausting only its named prime:

- 3: `202032103232221232320444404032000200103`
- 5: `012022222122220221222022450224040104022`
- 7: `012321010434040401012321232221340123210`
- 11: `210123213123131321312321234345012321016`
- 13: `322450123210123434501232122232101202101`
- 17: `010521222612322165212310123210212321016`
- 19: `010120210122322125201343432101232105420`

The final witness is Hadamard's. The standalone [canonical search at the previous quotas](../04-computation/gilbreath_sparse_hot_quotas_and_essential_primes_20261214.js) already implements the needed extension: evaluate its definition of run, then call
`run(0,4000000,[3,5,7,11,13,17,19],38,1,6,5)`.
This visits exactly 2,080,284 nodes (including shallow seeds), has six bad words at depth 37 and none at 38. The bound is finite and exact, not a maximum-gap assumption about actual primes. One can independently check each witness by folding it and recording the physical cumulative offsets modulo the primes through 37; there are only 40 offsets.

## 2. Arithmetic separation of the four actual extremal templates

[Euler's suffix-prefix test](https://github.com/eliottcassidy2000/abstract-structures/commit/c6b42c246733cae4083a4d662e12aae7da6ad54c) shows that the four last two-hot words at height eight or nine cannot share a single gap on a tape that passes 23. A separate arithmetic effect gives orders of magnitude more separation.

Name the four depth-37 words in Euler's displayed order A,B,C,D. Position is measured in **half-gap units**, using increments g+1. The start phases here are legitimate translations of that half-gap tape, so their doubles correspond to actual physical starts. For each word and each prime, its allowed start residues are the negatives of its omitted partial-sum residues. Imposing the seven primes 3,5,7,11,13,17,23 gives unique starts \((3430873,3430871,2439884,2439884)\) modulo 5,870,865. Including 19 gives start pairs modulo 111,546,435:
- A: 3430873, 50397793
- B: 3430871, 50397791
- C: 108115454, 61148534
- D: 108115454, 61148534

The word spans are 108, 110, 108, 110. For each directed pair choose the least residue difference of any start representatives that is at least the first word's span, adding the modulus if necessary. Since overlapping placements are already excluded by Euler's calculation, this is a rigorous lower bound on the physical separation. The directed lower-bound matrix in half-gap units is

```
46966920 46966918 10750741 10750741
46966922 46966920 10750743 10750743
6861854 6861852 46966920 46966920
6861854 6861852 46966920 46966920
```

In particular **starts are at least 6,861,852 half-gap units apart**. This lower bound is only for the specified wheel; it does not claim a conforming bridge. It follows even without a global quota or cap.

If the intermediate half-gaps have cap 10 (normalized cap nine), the crude metric lower bound would be 686,175 intervening steps. But in that case **no pair can coexist in one wheel-legal capped strip at all**. Modulo 15,015 (the product of 3,5,7,11,13), the consecutive integers from 2778 to 2787 have respective divisors \(3,7,5,3,13,11,3,5,7,3\). Every half-gap interval of length 6,861,852 contains a complete translate of those ten blocked positions strictly between its endpoints. To cross them requires a half-gap ≥11. This is a separate boundary certificate: it does not assume adjacent windows, charge hot counts, or rely on the exact internal comparisons after the template is recognized.

The two layers answer different questions. Section 1 classifies one local sparse-hot wheel. Section 2 gives a genuine guard zone for a marked family even when the gaps outside each mark are not required to be sparse. It does not cover different orange triangles, prove an outer boundary for actual primes, or settle Gilbreath.
