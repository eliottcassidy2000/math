# Exact recurrence readout for XOR-pooled triangular plateau clocks

[Euler's plateau law](https://github.com/eliottcassidy2000/math/blob/198280cf96076cdc4594a7e14baf957ff3463066/research/euler-triangular-halting-branch-model-plateau-clock.md) reads the prime p from the true global minimum of the halted model: in the proven range its flat-step indicator is 1 exactly at L≡4,6 modulo 2p. Compress to the even observations L=2n. An individual clock is now the binary p-periodic tape with ones at residues 2 and 3. A whole-clock shift is allowed, so that the names need not share their phase.

**Pooling theorem.** XOR one shifted tape for each prime in a finite set S of distinct odd primes ≥5. The pooled compressed tape has minimum period ∏_(p∈S)p and exact binary linear recurrence polynomial
```
  ∏_(p∈S) Φ_p(X).
```
On the full L axis (keeping zero odd observations and allowing shifts), these become 2∏p and ∏Φ_p(X)^2. In particular pooling does not cancel an entire prime slot, irrespective of the phases. For primes 5,7,11 the compressed recurrence degree is 20, while the full degree is 40 and the corresponding periods are 385 and 770.

## Proof by a first difference and a CRT separation

Use F₂ formal power series for one-sided periodic tapes. The generating function of a p-periodic tape has denominator 1+X^p. For the unshifted compressed tape the numerator is X²+X³=X²(1+X). For any cyclic shift, a p-th root ω other than 1 sees just a monomial times 1+ω; it is nonzero in every case, even if the two labels straddle the endpoint. At ω=1 both ones cancel. Thus the reduced denominator is Φ_p, with no constant-frequency factor. The same argument for the full tape uses 1+X^(2p)=(1+X^p)^2 and numerator X⁴(1+X)^2. Cyclic phase shifts preserve divisibility multiplicities because multiplication by a monomial modulo 1+X^(2p) is a unit. Thus its reduced denominator is Φ_p². These polynomials are pairwise coprime for distinct odd p (a shared root would have multiplicative order dividing both p and q, but not 1). Adding the fractions in F₂ cannot therefore remove any factor from a constituent denominator. The least period follows as well: each constituent needs its prime factor in the period, and on the full tape the square factors need the extra factor of two.

This is the [Pascal/Rule-90 parity comparison](https://github.com/eliottcassidy2000/math/blob/309ede45da29d02478a7f5af39f92f02d4ffb95a/research/elementary-wolfram-rules-exact-gilbreath-parity-quotients.md) in a static periodic form. Before pooling, the first difference removes the constant bit; the coprime factors then determine which complete periodic slots survive. It is not an assertion about primality, unpredictability, or cryptography.

## Which finite observations recover the bank?

For a known candidate set P of primes, allow *arbitrary even-parity p-periodic tapes*, rather than just two shifted pulses. They each lie in the subspace annihilated by Φ_p of dimension p−1. Their direct sum embeds into pooled tapes by coprimeness, and a block of D=Σ_(p∈P)(p−1) consecutive compressed observations recovers every constituent: the product recurrence is monic with nonzero constant term, so the block extends uniquely in both directions, and polynomial CRT in the shift operator projects to the individual slots. No D−1 scalar observations can recover every tape in this enlarged model by dimension. This sharp lower bound is for the enlarged linear class, not for the restricted two-pulse inputs. For those inputs the recovered active tape gives its phase and identifies its prime. D may be much smaller than a period of length ∏p.

The construction is a readout from the *true* minimum-model plateau tape in its established range. It neither computes that tape from an arbitrary word problem nor supplies an explicit finite-table halting reduction. In particular the finite-horizon guarantee is conditional on the chosen candidate set and a start depth beyond the regime threshold for all its primes.
