# Recovering the missing twelve and pairing the five prime colors

**The two tournaments now have ordinary Hamiltonian-path counts exactly \(65539\) and \(7\cdot65539=458773\).** The lower 51-vertex host stays fixed. On the 91-vertex upper host, 27 specified arc reversals preserve all five physical marks, increase their tetrahedral sum from 229380 to 229386, and take the number of directed pentagons at original mark 8 from 56 to 57. Thus \(H=2S+1\) at both endpoints. Every one of the 4,095 possible first flips was checked. The 67 preserving the equality all exchange unmarked twins. Hence keeping equality after every individual flip confines this host to its starting marked isomorphism class. An 18-flip variant keeps the five marks and a five-flip variant uses a recalibrated set of marks. These are existence bounds. [Witnesses, proof and arc lists](REPAIR.md)

**There is a complete matching of the actual Frobenius colors with growing ABC memory.** For each fixed \(0<\mu<10^{-8}\) and \(B>0\), one can partition all rational primes congruent to 1 modulo 5 into quintets. At scale \(P\) their members share three prefix counters modulo five and \(\asymp P^\mu\) ABC letters. Each quintet has diameter \(O_{B,\mu}(P/\log^B P)\) and admits actual prime ideals of colors 0 through 4, with color zero singled out by the Fibonacci congruence. The matching can depend on \(B,\mu\). The packet \((211;2711,6311,6481,8641)\) shares the next seven letters CACABCA. The fixed-field short-interval and twisted prime estimates, the treatment of queues under refinement, and a finite example with 21 letters are in [the arithmetic pairing proof](ABC.md).

**The remaining square-root upper bound has an exact transport criterion.** Repeat each Fibonacci-zero prime four times in one sorted list \((s_j)\) and put the nonsplit eligible primes once each in another \((n_j)\). The convergence abscissa of \(\sum_j|s_j^{-\sigma}-n_j^{-\sigma}|\) equals the supremum of the real parts of the nontrivial zeros of this Hecke factor. The cost diverges at the endpoint and grows at least logarithmically on approach, even though the five colors can all be paired. A formal packet at a common norm has Euler factor \((1-z^5)^{-4}\); its correction at the true five prime norms accounts for the remaining analytic question. The square-root upper bound and the arbitrary-prime Chan–Pak realization remain **OPEN** here. [Euler-product factorization, proof and finite check](TRANSPORT.md)

**Third- and fifth-power sampling have different scopes.** A general bounded-variation example can hide a pole at \(1/3\) on a cubic mesh or \(3/5\) on a fifth mesh. For the genuine smoothed Holtz prime coefficients and for this specific golden Hecke factor, fifth-power sampling retains all poles strictly to the right of one half. For the golden factor the input is the zero-density theorem for its degree-five field. A one-sided \(O_\epsilon(T^{5/2+\epsilon})\) upper bound on the corresponding fifth-sample sums would prove the desired zero exclusion. The paper's signed arithmetic bound on finite places remains a separate hypothesis. The note translates §§1–5, including the auxiliary twist, both cutoffs, the exterior powers and the role of \(p,p^3,p^2qr\) in the squarefree-kernel rows. [Holtz translation, analytic proof and source links](HOLTZ.md)

**The five-vertex tiling has an exact binary multiplication law for these primes.** Acting on the even-weight subspace of five binary coordinates gives twenty faithful 4×4 matrices. Every eligible Frobenius translation is a product of two reflections whose tournament halves are self-converse. The two ordered tile isomorphism classes and four diagonal bits distinguish at most 19 of the 20 states over all 720 symplectic bases. One labelled arc completes a decoder in the displayed basis. The free-to-total count is \(6/10\); squaring the free-to-forced odds gives \((6/4)^2\). Poisson sampling the number of independently selected mirror pairs gives a precise probability ratio that recovers every MRB summand. [Matrices, census and MRB construction](MATRIX.md)

The inherited starting points are the [Fermat four-flip boards](../five_site_fermat_lifts_20261203/LIFTS.md), the [three certified zeros](../golden_prime_seams_20261203/PRIME.md), and [Holtz's original paper](https://arxiv.org/html/2612.03144v1). A hostile control changes the rooted pentagon reading correctly while missing the Hamiltonian endpoint. A separate obstruction erases the additive trace sum in an identity product of opposite translations. The marked arcs, endpoints and prime norms are retained for those respective reasons. These are session research results.

## Reproduce

Run from this directory. Python-FLINT is used for the finite interval check in the sampling proof.

```sh
python3 -B verify_repair.py
python3 -B -O abc_pairing.py
python3 -B -O matrix_ports.py
python3 -B transport_check.py
python3 -B holtz_sampling_check.py
```
