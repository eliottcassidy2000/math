# Tournament lag covariances carry a signed dihedral symmetry

[Fermat's lag identity](https://github.com/eliottcassidy2000/math/blob/0fa2e7d84a26491a3d8b926d532ff658737e7a53/research/fermat-elliptic-tournament-lag-correlation.md) writes the centered smooth lag covariance as \(K(h)+q+1=-qT(h)\), where \(T(h)\) is the trace of \(y^2=x(x-1)(x-(1-h^{-2}))\). For \(h\notin\{0,\pm1\}\) and odd \(q\) in characteristic at least 5, one has
\[
 T(-h)=T(h),\quad T(1/h)=T(h),\quad
 T((h+1)/(h-1))=\chi(-1)T(h).
\]
Consequently on the four-punctured projective line these traces are equivariant under the order-eight dihedral group preserving the harmonic punctures, with sign character nontrivial if \(q\equiv3\bmod4\). No assertion is made about BSD rank or about a vector-space realization of global arithmetic data.

The first equality is immediate. For the second, put \(\lambda=1-h^{-2}\) and send \(x\) to \((x-\lambda)/(1-\lambda)\). The new Legendre parameter is \(\lambda/(\lambda-1)=1-h^2\). The change of leading coefficient is \((1-\lambda)^3\), a square. Thus the equality is over the ground field, not just a geometric isomorphism.

For the last equality set \(s=1/h\) and shift the root \(x=1\) to zero. This gives \(y^2=z(z^2+(1+s^2)z+s^2)\). Quotient by its marked point \((0,0)\). The standard marked 2-isogeny sends \(z(z^2+Az+B)\) to \(z(z^2-2Az+A^2-4B)\) (the map \(z'=y^2/z^2,\ y'=y(1-B/z^2)\) verifies the formulas away from the kernel). The new quadratic roots are \((1+s)^2,(1-s)^2\). Normalize by the first root, a square, to obtain the parameter \(\mu=((h-1)/(h+1))^2\) without a twist. Changing \(x\) to \(1-x\) multiplies the cubic by \(-1\) and gives \(1-\mu\), exactly the parameter of the transformed lag. Isogenous elliptic curves have equal trace, producing the last equality. This reuses the [marked two-isogeny chart](https://github.com/eliottcassidy2000/math/blob/61a53f7826581816cf057c76319578dd3d6d612d/research/gauss-elliptic-tournament-chebyshev-two-isogeny-cancellation.md) in a separate tournament statistic.

## Forced exact cancellation

In the range \(q\equiv3\bmod4\), write \(L=\{h,-h,1/h,-1/h\}\) and \(m(h)=(h+1)/(h-1)\). The group consists of the four sign-preserving maps defining \(L\) and the corresponding four sign-changing maps composed with \(m\): \(m(-h)=1/m(h)\), \(m(1/h)=-m(h)\), and \(m(m(h))=h\). If the two four-element sets meet, \(T(h)=0\). Comparing \(m(h)\) with the four elements shows this happens exactly when
\[
 (h^2-2h-1)(h^2+2h-1)=0.
\]
The other two comparisons require \(h^2=-1\), impossible in this range. The displayed roots exist exactly for \(q\equiv7\bmod8\), then form one four-element orbit and have \(K(h)=-q-1\) exactly. This classifies *symmetry-forced* zeros, not all zero traces. Every other smooth orbit consists of two sets of four with opposite \(T\); in the raw statistic their partner values sum to \(-2(q+1)\). The offset is essential: this is antisymmetry of the covariance only after adding \(q+1\).

For the sign character in the finite-field extension case, if \(q\equiv3\bmod4\), the extension degree is odd and \(q\equiv p\bmod8\); apply the ordinary criterion for 2 in the prime field. The excluded lags stay outside the formulas.