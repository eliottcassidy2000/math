# Recover the base Frobenius cycle type from unmarked Hall factorization reads

The [independent signed Hall fields over a fixed non-Galois base](https://github.com/eliottcassidy2000/math/blob/7c65a6fe8aa9498f5e41c29669480fddce9bddc5/research/hall_aligned_non_galois_base_full_signed_closures_disjoint_family_20261214.md) have normal-closure group ((C₂)^Ω)^t ⋊ G. The finite-field split-prime read is the top identity. Here we retain an arbitrary top Frobenius, but ask what can be recovered if all signs and embedding labels are subsequently erased.

**Exact theorem.** Fix an unramified top Frobenius class in G and let m_j be its number of j-cycles on Ω. Across t independent Hall extensions, conditioned on that class, the t ordinary polynomial factor-degree histograms are independent with the same law. One histogram N=(N_j) has probability generating function

    E prod_j x_j^(N_j) = prod_j ((x_j² + x_(2j))/2)^(m_j).

In particular the conditional first moments recover the entire base cycle type, even though one histogram can fail to do so:

    μ_j=E N_j=m_j + (1/2)m_(j/2),        m_a=0 when a is not an integer;
    m_j=Σ_{h=0}^{v₂(j)} (−1/2)^h μ_(j/2^h).

Thus this inverse proceeds along doubling chains with no ill conditioning: an absolute uniform error ε in the μ_j incurs error <2ε in every recovered m_j. If ε<=1/4, nearest-integer rounding is exact. This recovers cycle type, not necessarily the conjugacy class within G.

## The factor of two is a marked cycle holonomy

A j-cycle of top Frobenius permutes j pairs of opposite roots. On returning after j steps, the sheet sign is the sum of the j sign bits in that cycle. A zero sum produces two j-cycles upstairs; a one sum produces a single 2j-cycle upstairs. The sums on disjoint cycles use disjoint bits, so they are independent and fair. For several extensions their sign vectors are independent conditional on an actual top element by the full joint group; the law depends only on its cycle type, so independence continues after conditioning on the conjugacy class. [Chebotarev's factor-degree dictionary](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3) translates this uniform finite-group computation into a conditional density of prime patterns. Finitely many bad primes for the defining polynomial are discarded. The averaging inverse follows because N_j gets a contribution two from each positive j-cycle and a contribution one from each negative j/2-cycle.

There is a literal collision before averaging: over an S₄ top action the identity and the double transposition can both yield degree histogram 2+2+2+2 in one degree-eight field, the first via four negative 1-cycles and the second via two positive 2-cycles. The first moments separate them: the expected number of linear factors is four versus zero. This is not statistical independence across raw rational primes or any assertion about L-function zeros. As in the [clock-versus-cokernel dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md), the base period and the additional return information should be recorded separately before taking a quotient read.
