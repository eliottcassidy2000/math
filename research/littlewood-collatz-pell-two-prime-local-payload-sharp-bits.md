# Compressing the two-prime three-digit relay: 38 local bits, 37 pooled

The [sharp two-prime bank](https://github.com/eliottcassidy2000/math/blob/697d28468b69c4c37900d8322bf62ab6d3723c61/research/ramanujan-collatz-three-pell-digits-prime-ceiling-frontier.md) reads 157502497 and 3162011, giving the branch and the three live digits at 523, 3137 and 37643. Compress each answer to bits, but require a bit to be a predicate of **one prime's raw address**. The decoder may choose the next prime and next predicate based on all previous answers. The prime ceiling and old marks are unchanged.

| Fault model | Fixed local bits | Adaptive local bits |
|---|---:|---:|
| No faults | **38** | **38** |
| One flagged **bit** erasure | **40** | **39** |

This prices separate binary payloads on the *named* two-prime bank, not all possible banks at the same ceiling. An erasure is of one bit, not of a whole prime's address. If the primes' results can be pooled **before** encoding, the clean optimum is **37 bits** instead. Giving the second answer to the decoder before the first does not make the first packet smaller.

## The observation is a Cartesian product, not just a large set

At 157502497 the signed order is \(8·523·3137\). On each marked branch, the dyadic register modulo 8 is fixed. The branch-aware no-fold check in the cited bank makes the relevant address alphabet exactly \(M=2·523·3137=3,281,302\): one raw address for each branch and pair of early digits. At 3162011 the order \(21·37643\) is odd. The marked phase modulo 21 is fixed and common to the branches, and the no-fold test makes the alphabet size \(N=37643\). All \(MN=123,518,051,186\) pairs occur by the independence of the three remaining prime factors in the exponent. In particular, an address of the small prime is compatible with **every** address of the large prime. Each box represents actual shared-seed square joins, using a sufficiently large exponent.

## Binary costs

A local predicate cuts only one factor of the remaining product. In an adaptive clean protocol, answer each query by preserving the larger part of the factor it cuts. After \(i\) and \(j\) questions about the first and second factor there are at least \(\lceil M/2^i\rceil\) and \(\lceil N/2^j\rceil\) possibilities respectively. A leaf needs 22 and 16 questions; local ranks attain both. Pooling can index the product in \(\lceil\log_2(MN)\rceil=37\).

For a **fixed** one-erasure packet, vary just one coordinate and keep the other constant. Its local code must have distance at least 2. Puncturing one position makes the code injective, so each local rank needs an extra bit; parity attains \(23+17=40\). For **adaptive** erasure, send the same clean rank bits and, only when an erased bit is flagged, ask for the parity of its own rank. No local rank bit is repeated; all ranks are recovered in at most 39 transmissions. If the adversary erases the first bit, there are still all \(MN\) possibilities and the clean adaptive lower bound of 38 further answers applies.

Under the leading-logarithmic uniform distribution of the named product cells, the exact mean clean cost of any optimal local prefix protocol is
\[
 23-\frac{2^{22}}{3281302}+17-\frac{2^{16}}{37643}
 =36.9807684807\ldots .
\]
Fix either coordinate and suppress the questions to that coordinate; the remaining protocol is a prefix tree for a uniform independent factor. Thus each coordinate separately pays its uniform prefix optimum even under interleaving or feedback. Truncated binary ranks attain both optima. A pooled prefix code instead averages \(38-2^{37}/123518051186=36.8872966165\ldots\). This isolates the cost of local ownership of the answers, separately from the prime ceilings and from fault tolerance of whole raw reports.
