# Two rank phases can lock despite arbitrarily long opposite prime-sign controls

[Parmenides's eight-gap tape](https://github.com/eliottcassidy2000/abstract-structures/blob/e486202639dc821cff6816f68308b6346df5d1c7/abstract-concepts/gilbreath-stride-three-weighted-tetrahedron.md) shows why long monochromatic strings alone do not force recurrence on a prescribed rank phase. The obstruction holds at **every dyadic width n≥8**. A single character can be pinned to + on any two of three rank phases. All three characters can be pinned simultaneously on any one phase, but not on two. For a finite transition between an all-plus and all-minus plateau, the least span of the changed sites is exactly 2n−7 for the first two characters and 2n−5 for the product character. These are sign-tape statements, not constructions on consecutive primes.

## Polynomial construction and exact width

Write q_i=(−1)^{b_i}; S advances the input by one rank. In the [stride-three basis](https://github.com/eliottcassidy2000/math/blob/baacfc0ad2ba3d8aaacce58b6c277264c41edc29/research/littlewood-gilbreath-stride-three-weighted-cutoff.md), the exponents of the two basic potentials are Q and SQ, where
```
Q = (1+S⁴+…+S^(n−4))b = (1+S)^(n−4)b
```
over F₂. The product exponent uses one additional factor 1+S. Fix the one rank phase where the output is allowed to be nonzero. Let d=n−4 for a basic filter (shifting the freed phase by one for SQ), and d=n−3 for the product. Put D_i=b_i+b_(i−3); this three-rank difference tracks the transition separately on its three sublattices. A finite transition from all plus to all minus is equivalent to a finite D with odd sum on each phase, integrated separately with b=0 far to the left.

Take δ to be a single pulse in the freed rank phase and set
```
D = (1+S+S²)^d δ.
(1+S)^d D = (1+S³)^d δ.
```
The output on the right is confined to the freed phase. Integration by three-rank differences cannot leak into the other phases, so the two other output phases remain zero. Modulo S³+1, the element 1+S+S² is idempotent; its positive powers have coefficient one in every rank phase. Hence D has exactly the required odd sums and the right plateau is all minus. Negate or repeat the same bridge, spacing its translates by multiples of three, to produce arbitrarily long plateaus of *both* signs without breaking the pins.

Minimality: encode finite pulses by Laurent polynomials in S. Once two phases are pinned, every finite D satisfies (1+S)^d D=S^a g(S³) for some Laurent polynomial g. The order at S=1 of g(S³) equals the order of g at 1, since S³+1 has a simple zero at 1. Hence g(z) is divisible by (1+z)^d and D must be a translate of (1+S+S²)^d times a Laurent polynomial in S³. The span (largest exponent minus smallest plus one) of a nonzero product is the sum of spans minus one: neither extreme term can cancel. Thus D has least span 2d+1, achieved by the pulse above. For Q at n=8 and the freed output phase 2, one pulse gives flips at ranks −6, −2, 2, spanning nine ranks. For n=1024, the corresponding widths are 2041 and 2043.

## Exactly how many phases can be pinned

Pinning Q on two adjacent circular rank residues pins Q and SQ, and hence all three potentials, on the first of those residues. Pinning all three potentials on *two* residues would pin Q everywhere. A tail with constant Q then has q_(i+n)=q_i eventually, by comparing Q at i and i+4. This cannot coexist with arbitrarily long constant strings of both signs. Likewise if only the product is pinned on all three phases, comparing its values four apart makes q_(i+n)q_i eventually constant and the raw tape eventually 2n-periodic.

Thus a hypothesis asserting [Shiu-style monochromatic strings](https://doi.org/10.1112/S0024610799007863), even with both signs and every rank phase represented deep inside the strings, cannot by itself upgrade “some rank phase” to “each rank phase.” The control does not rule out a prime-specific adjacency theorem. It specifies that such a theorem needs information across the boundary of a monochromatic run or a genuinely mixed residue pattern, not just longer runs.
