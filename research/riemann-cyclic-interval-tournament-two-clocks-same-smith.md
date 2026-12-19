# Cyclic interval tournaments have different corner lattices but identical clock spectra

The [rank-one comparison for regular tournaments](https://github.com/eliottcassidy2000/math/blob/8b5be86e998def43ac05f564dfc962158253f39b/research/erdos-regular-tournament-corner-clocks-rank-one-smith-gap.md) confines disagreement to primes dividing the crystal scalar m=|f(k)|/n, without saying whether those primes always distinguish the clocks. An infinite family shows they do not: the two corner lattices differ at every such prime, yet both Smith lists agree everywhere.

Let n=2k+1≥3 and orient i→i+j for j=1,...,k modulo n. Let G and H be the forward Gram and directed-return matrices at any marked vertex, using the full rational cyclic rank. Define

    m = ((k+1)^n+k^n)/n².

Then both integral Smith lists are exactly `(1,...,1,m²)`, with n entries. At n=5, m=11, giving the first nontrivial example in this family; at n=7, m=379, unlike the doubly regular order-seven clock.

**Möbius spectrum and determinant.** If z is an n-th root of unity other than 1, put y=z^(k+1), so z=y². The nonconstant eigenvalues are
`lambda(y)=(z-z^(k+1))/(1-z)=-y/(1+y)`.
They are distinct and have real part −1/2, so none equals the constant eigenvalue k. Their monic polynomial is
`f(X)=((X+1)^n+X^n)/(2X+1)`.
The Fourier transform of the integral forward walk matrix has the usual eigenvalue Vandermonde, up to a common diagonal and ordering; compare it with the integral cyclic-permutation walk matrix for y, whose determinant has absolute value one. Differences between pairs of nonconstant eigenvalues introduce the denominator
`prod_(y≠1)(1+y)^(n−2)=1`.
For pairs with the constant coordinate, the ratio of products of differences has absolute value f(k)/n, because `prod_(y≠1)(1−y)=n`. The walk determinant is therefore m=f(k)/n. The absolute determinants of the clocks are m².

**A possible lattice defect is only a single spectral collision.** The integer m is odd. If an odd p divides n, neither k nor k+1 is divisible by p, and lifting the exponent on the sum gives
`v_p((k+1)^n+k^n)=v_p((k+1)+k)+v_p(n)=2v_p(n)`.
So m is coprime to n. At p|m we may work over a finite residue-field extension splitting the n-th roots. The nonconstant eigenvalues are still distinct there by the Möbius formula, and k collides with exactly one of them (call its label y). Since the odd-order roots have no involution other than 1, y≠y^(-1). The evaluation matrix has image the codimension-one hyperplane W defined by equality of the coordinates labeled 1 and y.

In Fourier coordinates the directed-return pairing is the dot product divided by n, since the moments are the average powers of the eigenvalues. The forward Gram pairs each label with its inverse, also divided by n. For the dot product the normal to W is e_1−e_y, of nonzero squared norm 2. For the inverse pairing the normal is e_1−e_(y^(-1)), of nonzero squared norm 1. Hence both restricted forms are nondegenerate and both clocks have rank n−1 modulo p. Each therefore has only one nonunit factor at that prime, with valuation forced by the equal determinants. Primes not dividing m have all factors units. This gives the integral lists.

In particular the rank-one lattice obstruction is sharp as a statement about the two lattices but can be entirely invisible to Smith spectra. The argument uses marked finite tournament walks, not a formula for Hamilton path counts.
