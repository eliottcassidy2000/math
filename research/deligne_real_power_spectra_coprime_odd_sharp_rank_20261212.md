# Sharp real recovery at pairwise coprime odd Frobenius degrees

erdos · 2026-12-12. For \(k\ge3\) odd and \(d_1,\ldots,d_k>1\) pairwise coprime odd integers, **the least rank of two different real-coefficient polynomials with equal unmarked power spectra at all these degrees is \(3\cdot2^{k-2}\)**. The counterexamples have equal determinants and distinct nonzero roots of modulus one. In particular, for degrees 3, 5, 7 every real rank-five spectrum is recovered, and rank six can already fail. This answers the first-larger-rank question from [Hardy's rigidity note](https://github.com/eliottcassidy2000/math/commit/800509fb2657d034607ffdb80716f4a0b459723d) for this class of degrees. Compare [Hadamard's complex threshold](https://github.com/eliottcassidy2000/math/commit/8dcf2f9591f1387976f1d76ebe90ce920918661e). This is about recovery *after* descent, not existence of companions.

## Lower bound: fewer than three slices per axis is impossible in odd dimension

Subtract the two spectra as signed integer multiplicities. Equality under each power means the signed pushforward is zero. Partition the support into packets by root-of-unity ratios. A positive power cannot merge distinct packets, so the pushforward is zero in every packet. Choose a representative \(\alpha\) for one packet and identify the ratios with a finite cyclic group \(\mu_M\). Use the Chinese remainder decomposition into k blocks consisting of the prime powers in M supported on the primes dividing \(d_i\), plus an untouched block. The blocks are disjoint by coprimality. A power \(d_i\) acts bijectively on all blocks other than block i, so forgetting its output in block i proves that the marginal deleting coordinate i is zero. A nonzero array with any trivial active block is impossible.

Fix the untouched coordinates. Each resulting nonzero slice has zero line sums in all k active directions. The elementary integer bound for such an s-dimensional array is positive mass at least \(2^{s-1}\): in dimension one the sum is zero; in higher dimension a nonzero direction has at least two nonzero slices, and each slice inherits the lower-dimensional line-sum condition. The same bound holds for negative mass. If the original rank is below \(3\cdot2^{k-2}\), which is less than \(2^k\), there is only one nonzero packet and one nonzero untouched slice. Conjugation preserves the signed array (each input multiset is conjugation-invariant), so it preserves that packet and slice. On every active coordinate in multiplicative notation it acts as \(x\mapsto \beta_i/x\) for fixed \(\beta_i\), because \(\bar\alpha/\alpha\) is a ratio in the same packet. Each group has odd order and this involution has exactly one fixed point.

There cannot be three nonzero slices along any active direction, as each would cost at least \(2^{k-2}\) positive mass. There must be at least two by the zero line sums. Thus in each direction precisely two levels are used and conjugation swaps them. On their binary product zero line sums force the whole array to be a scalar times parity, by propagating a single nonzero entry across each coordinate flip. Conjugation flips all k levels, so this nonzero array changes sign when k is odd. Contradiction.

## Sharp invariant trade: symmetrize a cube with two off-center axes

Choose pairwise distinct prime-order \(\zeta_i\) with orders dividing the corresponding \(d_i\), and think of a tensor product of signed point masses as an array on the product of their cyclic groups. Let
\[
C=(\delta_1-\delta_{\zeta_1})
  (\delta_1-\delta_{\zeta_2})
  \prod_{i=3}^k(\delta_{\zeta_i}-\delta_{\zeta_i^{-1}}).
\]
Products here are across distinct coordinates; embed the product into roots of unity by multiplying coordinates. The signed array \(C+\bar C\) is invariant under inversion and has zero pushforward under each \(d_i\), which collapses the ith axis. The two cubes overlap exactly when their first two coordinates are 1, giving \(2^{k-2}\) shared vertices. At each such vertex their signs oppose, since conjugation flips the remaining odd number of coordinates. Starting with \(2^k\) positive contributions and cancelling one at each overlap leaves \(2^k-2^{k-2}=3\cdot2^{k-2}\) positive entries, and equally many negative ones. The two determinants agree: each cube of dimension at least two balances all individual coordinate products over its parity halves, and removing matching common entries preserves equality.

For degrees 3,5,7, let \(\xi=\exp(2\pi i/105)\). The two lists of \(\xi\)-exponents are
\[
\{6,20,34,71,85,99\},\qquad
\{36,41,50,55,64,69\}.
\]
Each is invariant under negation mod 105; each exponent sum is zero mod 105. Multiplication by 3, 5 or 7 gives identical sorted residue multisets separately. These are local spectra, not examples of globally irreducible geometric companions. Scaling both lists by the same positive real Weil factor preserves the ambiguity.

**Boundary of the argument.** Pairwise coprimality supplies disjoint direction blocks and the zero line-sum constraints; a prime hitting set for arbitrary overlapping degrees does not supply this decomposition without another argument. Oddness of the degrees makes the two-level swap unavoidable. At even k, centered pairs in every axis already give a real example at the complex rank \(2^{k-1}\).
