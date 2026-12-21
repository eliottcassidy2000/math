# Exact mixed-frame density for Burns's finite MRB radical packets

Combine [Shannon's dyadic guard](https://github.com/eliottcassidy2000/math/blob/94a8e198e04890d6ebefdcf8e6c8f6d20c1e6dc3/research/shannon-mrb-dyadic-frobenius-half-guard-correlations.md) with his [maximal radical frames](https://github.com/eliottcassidy2000/math/blob/e281cfb601daf323122c9d3a7ab84d754500eb51/research/shannon-mrb-maximal-radicals-two-frobenius-frames.md). The same finite edge packets come from [Burns's cube-edge interpretation](https://marvinrayburns.com/ThegeometryV11.pdf); this says nothing about the infinite MRB limit.

Fix N≥8. Request full-cycle reductions in a set F of maximal packets X^(M_q)−q and in a set T of named dyadic packets X^(2^s_q)−q with s_q=v₂(M_q)≥1. Write D for the set of odd primes dividing some M_q with q in F, and k_p for the number of those M_q divisible by p. Enlarge T to U by adding each even-degree q in F, since those full packets also require the dyadic test. Let f count the odd q in U outside D.

Filter the four odd classes a mod 8 using three rules:
1. If 2 is in U, keep only a=5.
2. For any odd q in U with s_q≥2, require a≡1 mod 4.
3. For each odd q in U∩D require q≡3 mod 4 and a≡3 mod 4.

Write R for the classes remaining. The exact density of meeting **every** request is
```
(|R|/4) * 2^(−f) * product_(p in D) (p−1)^(k_p−1)/p^k_p .
```
In particular feasibility is exactly R nonempty, not just pairwise feasibility among the requested maximal packets.

## Proof

Use the [affine tuple group](https://github.com/eliottcassidy2000/math/blob/265b23922a825f531080a9ee16f57058c1a4d483/research/shannon-mrb-full-normal-closure-dyadic-four-phase-wrap.md). Uniform counting gives Frobenius density by Chebotarev, since all full-cycle criteria are invariant under conjugation. Each p in D requires a≡1 mod p once, at cost 1/(p−1); conditional on a, its k_p translations are separately nonzero mod p at cost ((p−1)/p)^k_p. These are independent over distinct odd primes and lanes by the tuple description and CRT.

The dyadic full cycle needs the common mod-four guard at depth≥2 and nonsquareness of the base. For odd q in D, a≡1 mod q forces the quadratic symbol to be determined by reciprocity, so only rule 3 can give nonsquareness. For odd q outside D its quadratic bit is still fair conditional on the mod-eight class and all the required odd multiplier guards. Such free bits are independent over q and of the odd translations. For q=2 its required sign and mod-four condition together give a=5. This accounts for each factor and proves the formula.

## Two checks against multiplying the marginals

- At N=24, the maximal packet for 2 has odd guard set {3,5,7,11}. Request it together with any one dyadic full-cycle packet on those bases. Each request is individually feasible, but no mixed request is: the full packet's mod-eight class is incompatible with the reciprocity sign after its shared odd guard has been imposed.
- At N=144 the maximal packets for 43 and 47 can be read together, and share the odd guard p=3. The density is 1/(9·43·47), **four times** the product of individual densities. The factor four comprises two from sharing the mod-four frame and two from imposing the same odd congruence only once. There is no extra correlation of their translation coordinates.

Thus there are both positive shared-guard factors and an exact zero from a conflicting shared guard. Averaging the separate lane scores does not retain either effect.
