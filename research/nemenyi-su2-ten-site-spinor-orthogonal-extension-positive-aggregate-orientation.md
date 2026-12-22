# Tenth orientation site: exact sixteen mixed reads, and strict positive-coefficient transport
2026-12-22. Extends the preceding octonionic sharp bank (n=3..9), and Riemann's equivalent 16-spinor construction for n=9. n denotes imaginary-vector slots after the trusted SU(2) Gram, not total paths.

**At n=10 the exact fixed mixed-linear orientation budget is 16+2E+F.** Moreover every sharp arbitrary-linear mixed bank can be realized with strictly positive coefficients on all named rooted triple volumes, with no extra reads. Positivity of the aggregate coefficients does NOT mean every aggregate is a single decomposable positive triple.

## An extra coordinate beyond the nine Clifford generators
Let S=O⊕O be the real 16-dimensional spinor space and on R^9=O⊕R define
Gamma(a,t) = [[tI,L(a)],[L(a)^T,-tI]].
The octonionic norm identity and polarization give
Gamma(x)Gamma(y)+Gamma(y)Gamma(x)=2<x,y>I.
In particular these are symmetric, and Gamma(x)^2=|x|^2I. Take any unit spinor psi and choose a unit phi perpendicular to the nine-dimensional subspace {Gamma(x)psi : x in R^9}. This subspace is isometric to R^9 since the above identity implies <Gamma(x)psi,Gamma(y)psi>=<x,y>. There are seven extra spinor directions available.

Split R^10=R^9⊕Re. Define a linear map T:Λ^3 R^10 -> S on the two exterior summands by
T(a∧b∧c)=Alt[Gamma(a)Gamma(b)Gamma(c)]psi,
T(e∧b∧c)= (Gamma(b)Gamma(c)-Gamma(c)Gamma(b))phi/2.
Use ordinary matrix composition; the octonion multipliers in Gamma do not have to associate.

For ANY orthonormal triple spanning a 3-plane in R^10, arrange two vectors b,c in its intersection with R^9 (dimension >=2). Write the third a=a0+te with a0 perpendicular to b,c. Anticommutation gives
T(a∧b∧c)=Gamma(b)Gamma(c)(Gamma(a0)psi+t phi).
The outside factor is orthogonal, and the two terms inside are orthogonal by choice of phi. Thus the norm is sqrt(|a0|^2+t^2)=1. It follows by basis change that T preserves the norm of every decomposable 3-vector. Its sixteen coordinates are an explicit nonvanishing detector on the whole Plucker cone. This succeeds without claiming ten symmetric anticommuting generators on a 16-dimensional real spinor (we only use nine plus an orthogonal spinor).

The determinant-line lower bound from [Stong's height theorem](https://www.sciencedirect.com/science/article/pii/0166864182900128/pdf) gives w_1^15 nonzero on Gr(3,R^10), so at least 16 mixed rows are necessary. Full-spark linear reencoding adds exactly 2E+F for arbitrary false reports and flagged erasures, as in the preceding proof. The map is a norm isometry on simple vectors, so retained-bank singular values price the conditioning; physical readouts can be arbitrarily ill-oriented near imaginary rank two, a distinct issue.

Replay: psi=(1,0), phi=(e_1,0) in O⊕O. Implemented Gamma via the Cayley-Dickson multiplication (x,y)(u,v)=(xu-conj(v)y,vx+y conj(u)), and used the signed sum of six triple products plus three times each signed two-product contraction with the tenth coordinate. For 4,000 pseudorandom integer triples with coordinates -4..4, the exact integer squared norm of this numerator equals 36 det Gram in all 4,000 cases. No floating roundoff.

This closes the first full step beyond the exceptional n=9 count of 15. The exact sequence up to n=10 is 1,4,7,8,8,8,15,16 (n=3..10). No claim yet for n=11.

## Strictly positive aggregate coefficients at exactly the same cost
This applies to ANY nonvanishing linear bank of rank q on Λ^3 R^n, not only ours. Pick a nonzero linear 3-form omega in its row space and three independent vectors u,v,w with omega(u,v,w)>0. Let t_1<...<t_n be distinct and take b_i^0=u+t_i v+t_i^2 w. Every ordered triple i<j<k has omega(b_i^0,b_j^0,b_k^0)>0 by the Vandermonde determinant. The n-by-n matrix B0 with these columns has rank three, but B=B0+epsilon I is invertible for arbitrarily small positive epsilon (det is a nonzero polynomial with leading coefficient 1). For sufficiently small epsilon all finitely many inequalities persist. Precompose the original bank with Λ^3 B. This preserves the nonvanishing property on simple vectors, since B is invertible, and now its row space contains the strictly positive coordinate vector omega∘Λ^3 B. Around it there is a relatively open positive cone in the q-dimensional row span. Choose q+2E+F rows from this cone such that every q are independent by avoiding the finitely many previous proper subset spans. Thus every aggregate coefficient can be strictly positive, and normalization to total coefficient mass one is harmless. There is no guarantee of an arbitrary prescribed coefficient box or optimal normalized precision. The result prices the fixed positive linear aggregate oracle, not Shannon's separate single-positive-mixed-triple (decomposable coefficient) oracle.

## Archive transfers
- [March S116n33 eigenvector algebra and the invisible zero mode](https://github.com/eliottcassidy2000/math/commit/405245fb37e65e3cdb7b830ad994c61f0ec49604): the old observable missed an orthogonal direction; here deliberately add a spinor in the orthogonal complement to detect the extra path without adding a full matrix generator.
- [Mixed-clock integral Pauli quaternion order](https://github.com/eliottcassidy2000/math/commit/5fbd6416952a045d0bc70b396fe6d405d689e2fd): the anticommuting pair mechanism is now a symmetric Clifford block in dimension 16, where a two-product and three-product share one output space. Not an integral quaternion-order claim.
- [Integer moment-curve facets and optimal parity clock caps](https://github.com/eliottcassidy2000/math/commit/902f94562eeff33c80b08d8fc200407ac7c41feb): positivity in a moment-curve configuration is transported to an invertible carrier. The triple Vandermonde signs here are the exact reason a positive output basis exists.

These are abstract linear orientation read counts and a norm identity, not a proof that a general noncommutative network realizes arbitrary sums of Wilson triple volumes.
