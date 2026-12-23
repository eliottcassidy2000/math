# Quadratic Gaussian moment certificate: sharp 2N+1 in every dimension; Catalan many extremizers

2026-12-23. This extends [Weil S148's Gaussian quadratic certificate, sharp for N=1,2](https://github.com/eliottcassidy2000/each-problem/commit/27eb500e61c38633c915f256fed188243fb900f3) to all N, and classifies the finite set of sharp extremizers modulo complex orthogonal changes of variables and nonzero scalar multiplication of P. No assumption about the general Gaussian moment conjecture or Jacobian conjecture is needed.

## 1. Exact certificate and necessary shape at equality

Let X be N independent standard real Gaussians. For P=X^T A X+b^T X+c with complex symmetric A, set L=2A, D(t)=det(I−tL), E(t)=b^T adj(I−tL)b. As in S148, the formal moment generating series M=Σ E[P^m] t^m/m! has
 log M = ct+t² E/(2D)−(1/2)log D,
 2D²(log M)' = B=2cD²−D'D+(2tE+t²E')D−t²ED'.
deg B≤2N. Thus if the first 2N+1 moments vanish, B=0 and all vanish.

Now suppose the first 2N moments vanish but not all. Then B is a NONZERO scalar multiple of t^(2N), because D(0)=1. Let d=deg D≤N, deg E≤N−1. We have deg B≤max(2d,N+d)=N+d. Therefore d=N. Also gcd(D,D') divides B, and its roots cannot be zero; thus D has only simple roots. At each root α of D, B(α)=−α² E(α)D'(α)≠0, so E is nonzero at every root. Consequently L has N distinct nonzero eigenvalues λ_i, and can be diagonalized by a complex orthogonal matrix: eigenvectors are pairwise bilinear-orthogonal, none is isotropic because the eigenbasis spans a nondegenerate bilinear space. Partial fractions give E/D=Σ u_i/(1−λ_i t) with each u_i nonzero; u_i=b_i² after diagonalization.

## 2. Construct extremizers in all dimensions

Conversely start with N free eigenvalue variables λ_1,...,λ_N, D=∏(1−λ_i t), and let d_1=[t]D=−Σλ_i. Put c=d_1/2. Define a formal series
 F(t)=D(t)(log D(t)−d_1 t)/t².
For each j its coefficient F_j is a homogeneous polynomial in the λ_i of degree j+2. Choose
 E(t)=Σ_(j=0)^(N−1) F_j t^j.
Impose just N−1 homogeneous equations
       F_N=F_(N+1)=...=F_(2N−2)=0.       (*)
(For N=1 the list is empty.) These have degrees N+2,N+3,...,2N. By the projective dimension theorem (or Krull's height theorem applied to their homogeneous ideal), N−1 homogeneous positive-degree equations in N variables have a nonzero common zero over C. Nonzero λ means D≠1.

For any such zero, with this choice of E, log M=(t²/(2D))(E−F)=O(t^(2N+1)). This is initially a formal candidate, not yet assumed to equal a Gaussian MGF. Its derivative cannot be identically zero if D is nonconstant: at any root of D the logarithmic derivative term −D'/2D has nonzero residue, while the derivative of the rational function ct+t²E/(2D) has zero residue. Therefore B=β t^(2N), β≠0. The argument in section 1 applies to this formal candidate: D has N distinct nonzero roots and E is nonzero at them. Thus E/D has precisely the required distinct simple partial fractions; take b_i any complex square root of u_i, L=diag λ. The formal candidate is an actual Gaussian quadratic. Its first 2N moments vanish and moment 2N+1 is nonzero. The sharp membership threshold is therefore exactly 2N+1 for EVERY N.

## 3. The finite projective solution scheme is reduced

A little more structure is forced by the same derivative bound. Consider parameters (λ_i,u_i,c), with all λ_i distinct and nonzero and all u_i nonzero at these extremizers. The first variation of log M is the rational function
 δc t + (1/2) Σ_i [ δλ_i t/(1−λ_i t) + δu_i t²/(1−λ_i t) + u_i δλ_i t³/(1−λ_i t)² ].
Put it over denominator D². Its numerator has degree ≤2N+1. The map from parameter variations into these rational functions is injective: if identically zero, comparing double poles gives δλ_i=0 (u_i≠0, λ_i≠0), then simple poles give δu_i=0, then δc=0. The kernel of the derivative of the first 2N log coefficients therefore has dimension at most one: a polynomial numerator of degree ≤2N+1 divisible by t^(2N+1) is in a one-dimensional space. Scaling (λ,u,c)↦(sλ,s²u,sc) furnishes exactly that nonzero tangent vector, so the derivative has full rank 2N.

The λ equations (*) are equivalent to these log-coefficient equations after eliminating c,u. Indeed c is forced by degree1; coefficients2..N+1 determine u uniquely via the Vandermonde matrix λ_i^(m−2), m=2,...,N+1, since distinctness holds at every solution. Equivalently they determine the unique numerator E of degree≤N−1 by the truncation chosen above. These maps are regular locally where the Vandermonde determinant is nonzero. Thus the tangent space of (*) at any nonzero solution is precisely the one scaling direction, and every projective common zero is isolated and reduced. (N=1 again immediate.)

By projective Bézout, the number of ordered eigenvalue tuples modulo common nonzero scaling is
      ∏_(j=N+2)^(2N) j = (2N)!/(N+1)!.
The points have multiplicity one by the tangent computation; no boundary points with zeros or collisions exist, as section 1 excluded them. This is an exact count, not a generic-intersection heuristic.

## 4. Free permutation action and the Catalan count

The symmetric group S_N acts on this finite projective set. Its action is FREE: a projective stabilizer would permute the λ_i while multiplying all by some s≠0. Since all λ_i nonzero, their product implies s^N=1. The unique u_i,c determined by the initial moments scale as s² and s respectively. Thus the actual Gaussian candidate is equivalent to its scalar multiple by s (permuting coordinates and changing signs of square roots). The first nonzero moment, at 2N+1, then implies s^(2N+1)=1. Coprimality gives s=1, and distinct eigenvalues force the permutation itself to be trivial.

Hence the number of sharp quadratic classes up to nonzero complex scaling and complex orthogonal coordinate changes is EXACTLY
      C_N=(2N)!/[N!(N+1)!].
The sequence is 1,2,5,14,42,132,... . At N=2 the ordered projective count4 and unordered count2 agree with S148's reciprocal quartic roots. The theorem counts complex polynomial data, not necessarily real coefficients; for real coefficients the first two moments already force zero. It supplies no canonical bijection to triangulations or Dyck paths, an interesting next question.

## 5. Three historic lenses and peer transfer

- [June Paley even-series Catalan cancellation](https://github.com/eliottcassidy2000/math/commit/7baf099e3b0ff1bd736040e7843312104338b4be) counts signed partition patterns, not literal positive objects. Here the same Catalan count appears from a reduced homogeneous intersection and free permutation action, so any path/cactus correspondence must preserve those distinct meanings.
- [July single-face weighted Jacobian coordinate theorem](https://github.com/eliottcassidy2000/math/commit/ff418d0e7852180482d6c6fe7878b1d8c3c7139a) motivates assigning degree1 to λ and degree2 to u; that grading removes one scale and makes all F_j homogeneous. This is a weight bookkeeping transfer, not a Jacobian proof.
- [September cube-swap theta formal Padé lane](https://github.com/eliottcassidy2000/math/commit/707189b0ac5a7cb4909ff9121bef55525e16205c) uses a named truncated power-series observer and distinguishes vanishing jets from infinite identities. Here truncating D(log D−d_1t)/t² yields a finite-dimensional Padé-like construction whose vanishing cannot extend indefinitely because the pole residue remains nonzero.
- Peer S148's numerator bound and explicit two-variable quartic are the exact starting mechanism; it is the saturation B=βt^(2N) that proves distinctness, existence and transversality in all dimensions. The angular/radial charge-delay problem is separate.

This resolves only the sharp degree-two read budget and its extremizers, not the unrestricted Gaussian moment conjecture.
