# Exact finite-cap Fourier optimizer and a third-order inside-port witness (160)

Manifest only: 000160-circuit-size-to-depth, tree f88f434fa4c75e81ad59868ce0fe27a615b43077. Independent extremal mathematics. [159](https://github.com/eliottcassidy2000/math/commit/0fa7c300847642db4588afcfd4477c9a78bbbd67) gave the sharp inverse-square correction to the high-alias Toeplitz model. The asymptotic construction is in fact the unique EXACT optimizer for sufficiently large finite cap. It also reads whether spectral ports lie inside the original forced interval, a third-order signal invisible to the leading inverse-square correction.

Use 159 notation: I=[-a,a], top simple Toeplitz eigenvalue M*, normalized eigenpolynomial P, K unique atomic residual nodes u_r and weights w_r>0. Assume no node lies on the endpoints of I. This automatically holds for sufficiently small a at fixed K: the top eigenvector tends to the uniform vector as a tends to zero, whose polynomial has roots at the nontrivial (K+1)st roots of unity. The roots persist, and are outside I.

For large integer cap d, set D_r=d if u_r lies outside I, D_r=d-1 if inside. There exist unique local analytic weights W_r and centers x_r near w_r,u_r, solving the exact equations
   sum_r W_r exp(-ij x_r) sinc(j W_r/(2D_r)) = - int_I exp(-iju)du,
   j=1,...,K.
The Jacobian proof from 159 applies unchanged, and W_r=w_r+O(d^-2), x_r=u_r+O(d^-2). Each satellite J_r is centered at x_r with halfwidth beta_r=W_r/(2D_r); it stays in its original inside/outside status and the satellites are disjoint.

Define G*=1_I+sum_r D_r 1_(J_r). It is exactly feasible: on satellites it saturates the available cap d, off satellites it saturates only the lower bound 1_I. The exact moment equations guarantee all first K Fourier modes vanish.

## Exact global optimum, not just stationary point
Use
  Q_d(u)=prod_(r=1)^K (cos beta_r-cos(u-x_r)).
Because J_r are disjoint, the polynomial is strictly negative inside their union, positive outside (except at endpoints). Its constant coefficient is strictly positive for large d: the polynomial converges uniformly to prod(1-cos(u-u_r)), nonnegative, positive a.e. Thus for any feasible G,
  (G-G*)Q_d>=0
pointwise: on satellites G<=d=G*; off satellites G>=1_I=G*. Integrating removes all modes j=1,...,K, giving q0(M-M(G*))>=0. Equality forces exact saturation a.e. This proves uniqueness of the global optimizer and the exact finite-cap mass M_d=2a+sum W_r. The signed product, not a mere numerical Hessian test, certifies global optimality.

## New third-order inside witness
Put C_r=|P'(u_r)|² w_r³/12. The exact spectral identity M_d-M*=int |P|²(G*-1_I)du and the symmetric interval expansion imply
    M_d-M* = sum_r C_r/D_r² + O(d^-4).
Indeed center movement O(d^-2) gives only O(d^-4) squared displacement; changes in weights O(d^-2) give O(d^-4) in the width contribution; the centered odd-order Taylor terms cancel, and fourth-order terms are O(d^-4). Therefore
    M_d = M* + (sum C_r)/d² + 2(sum_(u_r in I) C_r)/d³ + O(d^-4).
The cubic coefficient vanishes exactly when all ports are outside the marked interval. In that case the moment system depends evenly on epsilon=1/d; analytic uniqueness implies the WHOLE mass expansion is even in epsilon. If any port lies inside, the cubic coefficient is strictly positive, reading the physical overlap that rank alone had discarded. This is a structural inside-versus-outside test, not a claim that every a produces inside ports. The node-at-endpoint case remains a separate cap-switch problem.

Roots: [centered table splice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md), [CRT opposite pair Ferrers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md), [affine orbit Frobenius rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md). Peer shifted Smith resonance changes a local cap while retaining the marked port; here changing the cap from d to d-1 at an inside port produces a measurable cubic correction. The finite bounded-density model remains distinct from an actual prime gap certificate.
