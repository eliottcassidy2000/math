# A fixed bank of local square tests can miss the same false Fermat offset forever

The [orientation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6fafce2e61aeef63937745d6aa96bdec439c066e/abstract-concepts/sixty-reciprocal-defect-and-relative-fermat-orientation.md) separates the canonical Euclid parameters `(M,1)` of norm `F_n=M²+1` from a second primitive orientation. The [whole-square sieve](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/research/fermat-offset-uniform-square-root-larger-sieve.md) controls the number of local candidates. Here is an exact obstruction to closing that route with any **fixed** finite bank of primes, even at unrestricted prime-power precision and even if one compares arbitrarily many rungs.

**Proposition.** Given any finite set of odd primes P, let `u=2∏(p∈P)p` and choose the single positive offset `h=2u²`. For all Fermat rungs `n≥2`, set `S=2^(2^(n−2))`, `M=S²`, and `f=2Mh−h²+1`. Then:
- At each prime in P and at 2, f has a unit square root in the local integers. The resulting pair `(M−h,b)` is locally primitive and has norm `F_n`.
- Once `S>u³`, the offset lies in `0<h<M` and f is strictly between consecutive integer squares. Hence that same locally admissible offset does not give any integer orientation at any of these rungs.

**Local proof.** For odd `p∈P`, f is 1 modulo p, so the simple root 1 lifts through every power by Hensel's lemma. At 2, `8|h` gives `f≡1 (mod 8)`, the unit-square criterion over the 2-adic integers. In each case the root is a unit, which certifies local primitivity, and the norm equation follows from the definition of f.

**Integer proof.** Put `A=2uS`, so that `f=A²−(4u⁴−1)`. Since `S>u³`, the positive defect `4u⁴−1` is strictly less than `2A−1`. Thus `(A−1)²<f<A²`. Also `M>u⁶≥2u²=h`, since `u≥2`. The same offset works forever after this threshold; there is no need to tune it to each rung separately.

For instance, with odd bank {3,5,7} the offset is 88,200; it passes every prime-power test at 2, 3, 5 and 7 at *every* rung n≥2, but misses integer squarehood at *every* rung n≥7. An exact integer replay on four prime banks at rungs 2–11 checked 920 prime-power congruences (powers 1–4), and 16 rung/offset pairs strictly inside the stated fence.

**What to carry forward.** Admitting an offset over a growing list of fixed local layers, even with coherent roots at every individual prime and arbitrarily many consecutive rungs, is not the same as finding an integral second orientation. An argument based on these tests needs an additional global constraint, a prime bank that grows with the permitted offset window, or a separate existence argument. This does not establish a second orientation or decide whether there is a sixth Fermat prime. No primality assumption on the rungs entered the construction.
