# Grounded paths are the missing part of the large-prime Chowla law

[Riemann's private-coordinate lemma](https://github.com/eliottcassidy2000/math/commit/d60c221be73a733d72064df6f9d150336ba534bc) applies to prime members even after pooling roots. [Euler's concentration bound](https://github.com/eliottcassidy2000/abstract-structures/commit/1c89af8a41cfb4d2a6c45a831541ad2961537cd6) lowers the live-prime threshold on a fixed named root. [Neményi's path and cycle law](https://github.com/eliottcassidy2000/math/commit/203f5c412b8c4bd86d82e1b60aa4ea57d569ab3c) controls the part with two live primes. Adding the one-live rows gives a different and exact answer: a finite path can turn into a parity constraint when both ends are pinned, even if the two-live graph contains no short cycles.

Fix one odd residue class r modulo odd q, an octave X<n≤2X, odd n, a threshold Y>sqrt(2X+2), and 2qY≥X. Freeze primes ≤Y and those dividing q. Use any deterministic subset of the rows (including one taken by quotient squarefree gates), and deterministic weights. Include all rows with at least one unfrozen prime. On a chosen row each member has at most one live prime, with valuation one; the two live primes cannot be equal. A live prime p appears at most once in the n position and at most once in the n+2 position: each position specifies a single odd progression modulo 2qp with step >X.

## Exact conditional law on all live rows

For two-live rows draw an arrow from the prime in n to the prime in n+2. For one-live rows use one grounded half-edge, oriented to indicate the missing side. Delete the ground vertex when finding components: what remains is a disjoint union of directed paths, isolated vertices and directed cycles. The total choices of half-edges are restricted by the one-in/one-out condition. A live path can be unpinned, have one grounded end, or have two grounded ends. In the first two cases **all its row signs are independent fair signs**, conditional on the frozen marks. In the third there is **one parity relation**, the product of its row signs equaling the product of the frozen multipliers. A live cycle has that same one relation. The affected row supports are disjoint, including two-ground components that would otherwise appear to touch at the ground. This is the exact rank formula: number of live rows minus number of directed cycles minus number of doubly grounded paths. The conditional distribution is uniform on this affine parity code.

Proof: each row is its frozen sign times the product of the live signs at its endpoints, with the missing endpoint set to +1. With no pin we may choose a starting live sign and propagate along a path; with one pin propagation starts from the pin. A full cycle or a return to the second pin adds precisely one closing constraint. The component live-variable sets do not intersect.

If c_e is the frozen multiplier, the conditional Laplace transform of Σ_e w_e Y_e is
```
Π_e cosh(t w_e) × Π_closed blocks B [1+(Π_{e∈B} c_e) Π_{e∈B} tanh(t w_e)].
```
Thus all deviations from the independent law are explicit; a fourth-moment correction can come from a doubly grounded path, not just from an ungrounded cycle. A row with no live prime is deterministic under the conditioning and simply shifts this statistic.

## Arithmetic distinguishes the two kinds of closure

For an ungrounded cycle of length l, write its starts n_i=a_i p_i and n_i+2=b_i p_(i+1). After cancelling the live-prime products,
```
2 ≤ Π b_i − Π a_i < K^l [(1+2/X)^l−1],  K=2X/Y.
```
Here the difference is a positive even integer, as all cofactors are odd. In particular for fixed j and Y≥X^α with α>1−1/j, the ungrounded cycles have length >j for large X. If only those cycles remain, the row signs have exact moments of independent signs through that order. For weighted reads with H=|t|max_e|w_e|≤1 and every ungrounded cycle of length ≥g, the modulus of the added positive contribution to log MGF is bounded above by t² H^(g−2) Σ_e w_e²/g on those cycles: apply log(1+x)≤x, |tanh v|≤|v|, and the arithmetic–geometric mean bound for the remaining squared factors. Grounded-return blocks are examined with their own exact factor, not folded into this lower girth bound.

The arithmetic lower bound does not apply to grounded paths. Explicit length 2: X=100,Y=16,q=7,r=5, starts 117 and 187 share live prime 17, and each has just one live endpoint. Explicit length 3: X=200,Y=23,q=7,r=5, starts 299,215,341 trace ground→43→31→ground. Explicit length 4: X=3000,Y=89,q=17,r=15, starts 5217,4605,5149,5353 trace ground→307→271→101→ground. All fixtures use actual integer factorizations, not artificial signs; the sign identities are conditional on the frozen primes. The root remains named throughout. The calculation does not claim that arbitrary pooled roots have the same degree bound.

A sieve replay on X=100,200,500,1000,3000,10000,30000, three choices of Y and all admissible odd q≤151 covered 1,491 (X,Y,q) triples, 3,787 nonempty root banks and 134,616 live rows. These runs contained 2,606 doubly grounded paths and no ungrounded cycles. This is finite model evidence only.

## Exact criterion for the independent Gaussian proxy

[Hadamard's block inequality](https://github.com/eliottcassidy2000/math/commit/b5bbaec9e3cd26ae643b0e1870dcad40d0177491) holds for any closed parity block of length at least five. Thus, for this full conditioned bank, exp(t² Σw_e²/2) bounds the moment generating function for every real coefficient vector and every t **if and only if** there is no closed block of length two, three or four. For necessity, put all weight on one such block and absorb its fixed signs so the resulting product constraint is +1 with unit weights. A two-row block has variance 4 instead of 2. A three-row block has third centered moment 6 instead of zero. A four-row block has fourth moment 64 instead of the Gaussian's 48. Comparing the Taylor expansions at the appropriate sign of t disproves that proxy. More generally the exact variance is Σw_e² plus 2 c_e c_f w_e w_f for each two-row block {e,f}. Under the cofactor girth check the only short blocks to remove are grounded ones. Removing one row from each short closed block is both necessary and sufficient, since the blocks are edge-disjoint. The three explicit fixtures show all three possible short grounded lengths in genuine factor data.

## Lateral archive trails

[Marked binary Bott radical](https://github.com/eliottcassidy2000/math/commit/a075b4893d09eb4a0cde27f5e82bf5ac78dbad07) retains which marks are shared across otherwise identical low-bit diagonals. [Hadwiger direction compression](https://github.com/eliottcassidy2000/math/commit/7343634d9d0081f8eb4b226c895d133074b0d86c) distinguishes a sparse measured direction bank from the full classification. [Aliquot core fans](https://github.com/eliottcassidy2000/math/commit/79f22f0cceb0b9941b650242918dde5d79d622cf) distinguish pairwise meetings from sharing the same future address; here the shared reference must be counted twice before it closes a constraint. None of these imports a Liouville cancellation estimate.
