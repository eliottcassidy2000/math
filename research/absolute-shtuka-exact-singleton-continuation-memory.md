# Exact arithmetic continuation memory: one marked append per root

The [prime-stencil replay](https://github.com/eliottcassidy2000/math/blob/c8ad2df8b316d8c84adc4b3fbb6e805ab040aafb/research/gilbreath-actual-prime-stencils-sharp-memory-through-width-six.md) distinguishes past buffers using common future inputs. Apply that distinction to the [marked interpolation overlap](https://github.com/eliottcassidy2000/math/blob/f62cc40e35c425f81157e47024ffd51cb81a7cc1/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md). This is an exact finite continuation model, not a global arithmetic shtuka.

Let R be a DVR of uniformizer pi and residue cardinality q. Fix distinct roots a_1,...,a_n in R, P=prod(T−a_i), and let the past state be an arbitrary integral polynomial f of degree <n. Hold the addresses fixed. For each i fix an integer e_i larger than every pairwise root valuation and positive. Allow a future singleton chart at any z_i with v(z_i−a_i)=e_i, carrying an arbitrary report y. Testing whether f on the original marks and y at z_i glue amounts to asking if y−f(z_i) belongs to P(z_i)R. Fixing merely *one* z_i per anchor already distinguishes every distinguishable pair of pasts.

Write C_i=v(P'(a_i)) and S=sum_(i<j)v(a_i−a_j). The least possible number of continuation states is

    q^(sum_i e_i + S).

The optimal state can be expressed as the feasible part of the n residue reports f(a_i) mod pi^(e_i+C_i). Used as a fixed bank of continuation comparisons, the n named singletons are also minimal: no fewer singleton addresses distinguish every state, even when each is read at its full available precision.

## Proof and full group

For the past difference h=f−g use partial fractions

    h(z)/P(z)=sum_i w_i/(z−a_i),   w_i=h(a_i)/P'(a_i).

For fixed z_i the linear read is h(z_i)/P(z_i) mod R. Substitute w_j=pi^(e_j)u_j. The coefficient matrix of the u_j has diagonal units and off-diagonal entries in pi R, because v(z_i−a_j)=v(a_i−a_j)<e_j for i≠j. It is invertible over R. Thus all n reads vanish precisely if every w_j lies in pi^(e_j)R. Replacing any z_i by another address in the same valuation annulus does not change this conclusion or the resulting equivalence relation. Distinct states yield incongruent f(z_i),g(z_i) at some fixed z_i; the same future report y=f(z_i) then accepts one and rejects the other. Conversely equal states accept exactly the same future singletons. This establishes necessity even when the continuation question asks for only one yes/no answer.

The indistinguishable lattice in the polynomial coefficient frame is generated freely by pi^(e_i)P(T)/(T−a_i). The determinant of the unweighted cofactor basis has valuation S (evaluate at a_i and divide its diagonal determinant by the Vandermonde determinant). The index gives the asserted state count. All generators are in pi R[T], so the quotient needs n generators modulo pi. A fixed bank of fewer than n singleton addresses maps to a product of fewer than n cyclic modules and cannot inject this quotient. Conversely the n fixed reads above do inject.

More precisely let Delta_j be the sum of the j least Smith exponents of the continuation state module. Then

    Delta_j = min_(|I|=j) [ sum_(i in I)e_i + sum_(i<k both in I)v(a_i−a_k) ].

To see this, use the unimodular pairing taking the coefficient of T^(n−1) in the remainder of a product modulo P. The monomial Gram matrix has zeros below the relevant anti-diagonal and ones on it; pairing P(T)/(T−a_i) with a polynomial evaluates that polynomial at a_i. Thus the weighted cofactor matrix is equivalent to the transpose of a weighted Vandermonde evaluation matrix. Fix j columns, one per selected root. Every minor before the weights is an alternating polynomial in the selected roots and hence divisible by their Vandermonde product over the integral coefficient ring. Choosing the j lowest degrees gives the Vandermonde itself. This proves the exact minimum. In this continuation problem the labelled valuation tournament really does determine every Smith exponent, in contrast to the cubic two-chart signed-minor example.

At p=2 with anchors 0,4 and equal annulus depth 3, use z=8,12. The state count is 2^8 and the Smith exponents are 3 and 5. Giving the second anchor depth 4 instead changes the exponents to 3 and 6, with a state count of 2^9. These are append-query memory counts, not height or nonvanishing estimates for the released proofs.
