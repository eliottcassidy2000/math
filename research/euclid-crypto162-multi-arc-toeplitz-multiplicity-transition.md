# Multi-arc topology controls spectral multiplicity: sharp bound and periodic splitting (162)

Manifest only: 000162-ram-time-in-less-space, tree 3a3b3cc1b1a1c531d05963fc1afc6ef00627b862. Independent finite harmonic geometry extending [161](https://github.com/eliottcassidy2000/math/commit/a007fdfde8a5782640535e3a6e17e0d140369c68). The user asks how recursive symmetry depends on topological spectrum. A circle with s disjoint marked arcs has a precise topological bound on degeneracy, attained by cyclically repeated arcs.

Let U be the union of s nonempty disjoint closed arcs with nonempty gaps, and let A be the n-by-n Toeplitz Gram of monomials 1,z,...,z^(n-1) on U. Then
  EVERY eigenspace has dimension at most min(s,n).
For n>s, EVERY nonzero eigenpolynomial has degree >=n-s.
Both are sharp. For s=1, 161 gave the more precise nodal law.

## Proof by sign topology
Let endpoints theta_1,...,theta_2s be cyclically ordered. The product of the 2s half-angle sine factors, with overall sign adjusted,
  F(u)=±prod_(r=1)^(2s) sin((u-theta_r)/2),
is a real periodic trigonometric polynomial of degree s, strictly positive in the interiors of U and strictly negative in the complementary gaps. For an eigenvalue lambda normalized by 2pi, 0<lambda<1; w=1_U-lambda has the same sign as F. Thus int wF|P|²>0 for any nonzero polynomial P.

If an eigenpolynomial had degree <=n-1-s, all polynomials z^j P for j=0,...,s would lie in the original degree budget. Eigenvector orthogonality gives int w |P|² z^j=0 for 0<=j<=s, and conjugates give the negative frequencies. That implies int wF|P|²=0, contradiction. If an eigenspace has dimension>s, the s highest coefficients may be set to zero by a nontrivial linear combination, producing exactly such a forbidden eigenpolynomial. This proves both bounds, with no assumption on generic endpoint positions.

## Exact cyclic replication
Choose a single arc I in the folded angle u and let U={t: st mod 2pi lies in I}. Only Fourier coefficients at multiples of s survive. Reorder monomial labels by residues mod s: A becomes the direct sum of independent copies of the SINGLE-ARC Toeplitz matrices. Write n=s q+r with 0<=r<s. The first r residue sectors have size q+1, the other s-r sectors size q. Empty sectors when q=0 are discarded. For r=0 all s blocks are identical, and every eigenvalue has multiplicity exactly s by 161. The lowest residue sector's eigenpolynomials have degree exactly s(q-1)=n-s, attaining the degree bound too.

When 0<r<s and q>=1, the two block spectra strictly interlace and are disjoint. Cauchy interlacing gives weak interlacing because the smaller matrix is the leading principal submatrix. Equality would force an eigenvector of the larger whose last coordinate vanishes: to see, diagonalize the small block and use the bordered determinant identity, or apply equality in the variational principle. That contradicts the full degree assertion of 161. Hence each larger-block eigenvalue occurs with multiplicity r, each smaller-block eigenvalue occurs with multiplicity s-r, with no cross collisions.

The top eigenvalue and the top high-alias marked-mass tariff are therefore governed by the larger residue-sector size when r>0; the full top eigenspace changes from dimension s at exact divisibility to dimension r after a one-site insertion. In the copied arc model the nodes inside/outside each arc are exactly lifts of the single-arc nodal pattern, while the extra monomial residue contributes fixed roots at the origin (not on the circle). This illustrates why the single-arc unit-circle-root theorem cannot be transferred without retaining the branch label.

Roots: [CRT opposite-pair Ferrers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md), [Sierpinski holes parity and trivalent clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md), [doubling-limit fiber entropy vs endpoint](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/doubling-limit-fiber-entropy-versus-endpoint.md). Peer mixed cycle-book and Paley block laws reveal exactly such residue-sector splitting in integral matrices. The theorem quantifies how many topological components can sustain a repeated eigenvalue, rather than merely observing a numerical degeneracy. No claim about actual primes or a general topology reconstruction.
