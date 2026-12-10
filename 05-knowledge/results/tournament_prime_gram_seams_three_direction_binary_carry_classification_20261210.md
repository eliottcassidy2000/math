# Repeated-prime Gram seams can be literal digit carries

December 10, 2026. [Shannon's consecutive-step prime blocks](tournament_prime_block_chiral_seams_3_5_7_and_single_contact_hamilton_gap_20261210.md) have one allowed Fourier direction in a Gram-preserving seam. Arbitrary cyclic prime blocks reveal a sharper separation:
* **Distinct primes:** the only such seams are uniform.
* **Same prime, three allowed directions:** every binary seam is a single stripe, a literal base-\(p\) carry, or its complement. The first example is the seven-vertex Paley block. It has exactly **968** labeled Gram-preserving binary contacts, of which **588** are carry contacts.

## The arithmetic separation of the seam space

For an odd prime \(p\), let \(f:\mathbb F_p\to\{0,\pm1\}\) be zero at 0 and be an odd sign function off 0. Its skew matrix is \(K_f(x,y)=f(y-x)\). For a second circulant block \(K_g\), possibly of another prime size, let \(M\) be the contact matrix, with entries \(\pm1\). Reversing both internal blocks preserves the skew Gram precisely when
\[
 K_fM+MK_g=0 .
\]
The scores are unchanged by these internal reversals because the blocks are regular. If just one of the two blocks flips, the condition instead says that each outside vertex sees that block uniformly: the relevant kernel is one-dimensional.

For primitive roots the internal eigenvalues are \(\lambda_f(k)=\sum_t f(t)\zeta_p^{kt}\). The only zero frequency is \(k=0\): a relation at a primitive root requires all coefficients of that degree-\((p-1)\) polynomial to agree, and \(f(0)=0\) rules it out. All nonzero frequencies are purely imaginary. A Fourier mode of \(M\) with frequencies \(k,l\) obeys the contact condition exactly when \(\lambda_f(k)=\lambda_g(l)\); right multiplication changes the frequency sign in that calculation.

When the primes differ, those values belong to \(\mathbb Q(\zeta_p)\) and \(\mathbb Q(\zeta_q)\), whose intersection is rational: their compositum is \(\mathbb Q(\zeta_{pq})\), of degree \((p-1)(q-1)\), the product of the separate degrees. Thus no nonzero frequency can match and \(M\) is constant. When the primes agree, equality at a primitive root forces equality of the coefficient vectors, since their difference has constant coefficient zero and is a multiple of \(1+X+\cdots+X^{p-1}\). The ratio \(l/k\) must therefore carry one sign word to the other by a multiplier. If there is none, the contact is uniform. Otherwise relabel to \(f=g\), and put \(H=\{a:f(at)=f(t)\ \forall t\}\). The nonconstant contact modes are exactly the frequencies on the lines \(l=ak\) with \(a\in H\). Equivalently, allowed contacts are sums of univariate functions of \(x+ay\) for \(a\in H\). The order of \(H\) is odd since it excludes \(-1\).

## The first genuinely multidirectional binary normal form

Suppose \(|H|=3\). Write \(a_1,a_2,a_3\) for its elements and \(I=(1+M)/2\) for the binary indicator. Each row and each column has the same sum \(k\), since no nonconstant Fourier mode is horizontal or vertical. Let \(n_i(t)\) be the number of ones on the line \(x+a_i y=t\). Taking the line sums of the Fourier decomposition gives the exact integral identity
\[
 p I(x,y)=\sum_{i=1}^3 n_i(x+a_i y)-2k.
\]
In fact each nonconstant univariate term contributes only to the line sums in its own direction, and \(\sum_{t}n_i(t)=pk\).

Reduce the identity modulo \(p\). Represent each \(n_i(t)\bmod p\) by the unique polynomial in \(t\) of degree at most \(p-1\). All terms of degree \(d\ge2\) vanish separately: for three distinct \(a_i\) the powers \((x+a_i y)^d\) are linearly independent over \(\mathbb F_p\), by their first three binomial coefficients and a Vandermonde. So all three line-sum functions are affine modulo \(p\).

If any \(n_i\) is identically zero modulo \(p\), its parallel lines are either empty or full. This is a stripe. Otherwise, a constant residue gives a constant actual line sum in \(1,\ldots,p-1\). The linear terms in the displayed identity show that either all three functions are constant or all three are nonconstant (two distinct directions cannot cancel). All constant functions would make the indicator constant, already covered. Thus each \(n_i\) now runs through the residues once each, with only the zero residue possibly represented by \(p\). Summing over one parallel class forces \(k=(p-1)/2\) or \((p+1)/2\), and taking the complement exchanges them.

In the first case \(n_i=[L_i]_p\), where \([\,\cdot\,]_p\) is the least nonnegative representative and each \(L_i\) is an affine form in the corresponding direction. Their sum in \(\mathbb F_p\) is \(-1\). Consequently the indicator is
\[
 I(x,y)=\frac{[L_1]_p+[L_2]_p+[L_3]_p-(p-1)}p
       =\mathbf 1_{\,[L_1]_p+[L_2]_p\ge p},\qquad L_3=-1-L_1-L_2.
\]
This is ordinary radix-\(p\) carry in two affine digit coordinates. Conversely this construction has exactly the required Fourier support and binary values. Its three line-count functions are all nonconstant, so it is not a stripe. No simultaneous reflection of the two block coordinates can fix a carry contact: it would reflect each direction within itself, whereas its corresponding line counts are all different.

For fixed order of the three directions, the vector of nonzero linear scalings of the \(L_i\)'s ranges over the \(p-1\) nonzero points of a one-dimensional kernel (the three linear parts sum to zero). The first two constants are arbitrary and determine the third. These parameters are read back from the direction line counts. Including complements gives \(2(p-1)p^2\) carry words. The single stripes give \(3(2^p-2)+2\), counting the two constants just once. At \(p=7\), the Paley sign word has \(H=\{1,2,4\}\) and the two counts are \(588,380\), totaling \(968\). For example choose \(L_1=2(x+y)\), \(L_2=4(x+2y)\), \(L_3=-1-2(x+y)-4(x+2y)=-1+(x+4y)\) in \(\mathbb F_7\); the carry across 7 is a Gram-preserving binary contact.

This gives an exact distinction between no mixed-prime direction, a single repeated-prime stripe, and a three-direction repeated-prime carry. The contact classification does not assert that every carry changes a Hamilton count under internal reversal; that requires a separate observer.
