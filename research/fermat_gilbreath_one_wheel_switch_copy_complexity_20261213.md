# Exact one-wheel copy complexity for erased Gilbreath switches

[Gauss's rational programming](https://github.com/eliottcassidy2000/math/commit/47bfe0d846d4328a681200939c8018fdc660a844) uses separate wheel factors. [Shannon's one-wheel construction](https://github.com/eliottcassidy2000/math/commit/95bf16eae1484ce7e9cbf60715074819a4f66f1c) allows several physical midpoint boxes to share the same logical bit. Here is the exact price of that resource, including a table with a sharp exponential cost. This is an arithmetic singular-series construction, not a claim about actual prime frequencies. There is no fixed gap cap.

## Exact normal form and price

Fix a positive integer-valued table V(x) on m logical bits. One prime is permitted to vary across settings; the entire union of all offset patterns is required to be admissible. A physical switch is one movable label controlled by one logical bit, with the other four midpoint-box labels fixed.

For each nonempty consistent partial assignment σ let I_σ(x) be its indicator. Exactly the following polynomials in such indicators are possible as the variable prime's vacancy count:
~~~
V(x) = B + sum_σ λ_σ I_σ(x),
B ≥ 1 and λ_σ ≥ 0 integral.
~~~
For a prescribed decomposition, let c_i^0 and c_i^1 count the occurrences (including multiplicity) of respective requests x_i=0 and x_i=1. The **exact physical switch cost** is
~~~
sum_i max(c_i^0,c_i^1).
~~~
For a prescribed table V, minimize this quantity over its decompositions. If asking for weights only up to a common factor, first make the desired rational table a primitive integer vector and minimize over its positive integer multiples as well. A fixed given prime might not be large enough; the theorem optimizes over one active prime of any size. Constant tables cost no physical switches.

**Lower bound.** Each vacancy is either permanent, impossible, or equivalent to a consistent conjunction saying every switch incident to its residue chooses its other endpoint. In particular each physical copy of bit i supplies at most one occurrence of each sign, at most one per endpoint, and if it supplies both the signs are opposite. Repeated requests by the same bit at a residue collapse to a single occurrence. A contradictory request gives an impossible vacancy, not a term. Union admissibility supplies at least one permanent vacancy. In a representation of a primitive integer table up to scale, the scale multiplying that vector must be an integer by gcd one.

**Attainment.** Use distinct target residues for every occurrence of a bonus term, even repeated terms. Pair the opposite-sign requests arbitrarily for each bit and leave surplus requests unpaired. A paired switch runs between the two corresponding target residues: it moves into each vertex exactly when that vertex's requested bit is false. An unpaired switch uses a target and a fixed filler residue 0. Choose target residues as distinct positive powers of four. Modulo a sufficiently large odd prime, no midpoint of distinct target residues, or of a target and 0, is itself a target. Choose B permanently vacant residues avoiding all endpoints and midpoints; this is possible by making the prime larger.

For a paired or unpaired edge with endpoints u,v put the midpoint box in a larger even-integer tape: choose its base in the residue (u+v)/2, its outer step M divisible by the prime and even, and choose 0<A<M even so that the two movable possibilities are u and v modulo that prime. All four fixed labels then lie at its midpoint residue. Read the logical bit with the polarity prescribed by the pairing. Space the boxes disjointly. Reserve whatever fixed fillers are needed to occupy all remaining residues other than the active targets and the B permanent holes. These fillers may all be placed outside the boxes. Each physical switch swaps the two middle gaps; inside the box their difference and the two end differences are invariant, and the box's outer raw gaps stay fixed. Thus the *entire* first difference row is unchanged. The construction uses exactly the stated number of copies. Finally isolate the variable prime by multiplying all offsets by the product of other primes up through the span of the undilated union. At those primes the union collapses to one class; beyond that span, the prime cannot divide a nonzero difference after multiplication unless it divides the multiplier, which it does not. The programmed prime and the common first-row property are preserved.

This is a finite optimization for a nonconstant table even when the common scale is unknown. For instance a known construction gives a finite upper bound on the cost. Across any hypercube edge, the vacancy count changes by at most the number of copies of its flipped bit, so a nonzero difference in the primitive table bounds the integer scale under that cost ceiling. For each such scale there are finitely many decompositions, since all conjunctions are nonnegative and have nonempty support.

## Sharp exponential example: the even-parity bonus

Use ratios 2 on even-parity settings and 1 on odd-parity settings. For m≥2 the least number of physical switches at one active prime is exactly m·2^(m−2). For m=1 it is one.

**Necessity.** Take the full alternating sum of V over the Boolean cube. This is λ·2^(m−1) when the primitive table is scaled by λ. Constants and non-full conjunctions have alternating sum zero. Each full conjunction contributes only ±1, so there must be at least λ·2^(m−1) full terms with multiplicity. Each bit is named in every full term. Therefore its max polarity count is at least 2^(m−2).

**Sufficiency.** Use baseline one and one full-assignment bonus for each even setting. For m≥2 each bit is equally often zero and one among the even vertices, so matching opposite requests realizes the lower bound. For m=2 this uses only two physical switches, both between the same two target residues, wired with opposite signs at the two targets. For m=3 it uses six rather than the twelve from giving every bonus its own independent copies. A one-setting spike of integer ratio R versus one uses exactly m(R−1) boxes: every coordinate edge out of the spike already forces R−1 physical copies, and the singleton bonus decomposition attains that bound.

## Optimal order of magnitude of the active parity prime

[Euler independently proved the exact parity copy cost](https://github.com/eliottcassidy2000/abstract-structures/commit/0837fa8603fe4203d39234ac3cadcbed0a6ca323). The same optimal number of switches suffices with an active prime of order 2^m, not just an unspecified huge prime. On even assignments, the final bit is the parity of the first m−1 bits. Pair on logical bit i<m by flipping it and the last bit; on the last bit, flip it and the first bit. Thus every pair toggles one free coordinate. Encode the free bits as 1+sum_j w_j y_j with positive odd superincreasing weights, taking each w_j as the least odd integer above the preceding sum. The final sum S is at most 2^m−2, and every paired difference is odd. For a prime q>2(S+2), the target residues lie below q/2, while their paired midpoints modulo q all lie above q/2. This lets all fixed box labels avoid the target set. Reserve 0 as the permanent vacancy. Bertrand's postulate supplies q=O(2^m), and every exact one-prime representation needs q≥2^(m−1)+2: at least 2^(m−1) bonus residues from the alternating sum, one permanent vacancy, and one fixed occupied residue. Thus both resource bounds are met simultaneously in order of magnitude for the prime and exactly for the copies. This does not bound the final offset span after isolation.

This separates three resources: free logical choices, independently acting residue wheels, and the number of physical labels that implement each choice. It is not a fixed-gap construction, a prime-tuples theorem, or a polynomial-hierarchy separation.
