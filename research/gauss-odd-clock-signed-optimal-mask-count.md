# The signed count of optimal shared-bit carriers

Combine [Hadamard's reciprocal-orbit mask count](https://github.com/eliottcassidy2000/math/blob/a94850c675d41c34e5b6cf54ebcdb1f9b1220da0/research/hadamard-odd-clock-optimal-shared-bit-mask-count.md) with the [Arf type formula](https://github.com/eliottcassidy2000/math/blob/d2c48c1d984e9ac5e01167fb24a1f67ccded37d2/research/gauss-odd-clock-shared-bit-unmarked-types-arf-rule.md). Let w be the total degree of a reciprocal orbit of irreducible factors of X^ℓ−1 over F₂, excluding X+1. Write σ=−1 for a singleton self-reciprocal orbit and σ=+1 for an orbit of two distinct reciprocal factors. Define
```
U(Z)=∏ (1+Z^w+Z^(2w)),
V(Z)=∏ (1+σ Z^w+Z^(2w)).
```
At optimal rank, the number of antipodal masks is [Z^(ℓ−1)]U. Each contributes one plus and one minus marked carrier. Among the masks without an antipode, the totals are [Z^(ℓ−3)]U and the signed plus-minus difference is [Z^(ℓ−3)]V. Each mask in this second class contributes two *marked* carriers of the same unmarked type.

Indeed the centered optimum divisor contains X+1 either zero times (antipode present) or twice (absent). In the latter case the degree available to the other factors is ℓ−3. The Arf formula says that only the parity of the exponent at singleton reciprocal orbits matters, exactly inserting the signed middle coefficient. This gives a count from the Frobenius orders of 2 at divisors of ℓ; no carrier enumeration is needed.

## Consequences and small landmarks

* At ℓ=3, the unique no-antipode optimum is plus.
* At ℓ=9, the unique no-antipode optimum is **minus**, the first odd length that supports one. Its centered polynomial is (X+1)²(X⁶+X³+1), so the only irreducible self-reciprocal factor at odd exponent is Φ₉. Lengths 5 and 7 have no no-antipode optimum: their nontrivial reciprocal blocks have degree 4 and 6 respectively, too large for ℓ−3.
* At ℓ=15, the nontrivial reciprocal block degrees are 2 (self), 4 (self), and 8 (paired). At degree 12 the assignments (2,2,0), (2,0,1), (0,1,1) give two plus masks and one minus mask, in addition to one antipodal mask.
* A mask supported on one parity of distances has p=X^ε f(X)², so every multiplicity in G is even. Consequently **every parity-restricted carrier without an antipode is plus**, whether or not it is rank-optimal. In particular the 9-clock no-antipode optimum must genuinely use both odd and even long legs.
* For the five known Fermat primes, the 3-clock has the exceptional additional plus mask without the antipode; for the other four, the known prime-length result forces every optimum to contain the antipode, so the marked counts split exactly in half between plus and minus. This is an identity about lengths, not a restriction on possible further Fermat primes.

The split distinguishes three things that the same auxiliary order cannot distinguish: paired reciprocal orbits, an odd self-reciprocal contribution, and the named antipodal leg. In [gluing-atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) terms, the ordinary counting product is only the unsigned shadow of the exact quadratic type.
