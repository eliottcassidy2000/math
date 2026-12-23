# Complete interval-Toeplitz nodal inertia: eigenvalue order equals number of roots inside the arc (161)

Manifest only: 000161-shallow-functions-sums-of-products, tree 92f059aaafc6822f2d81ebec03273f1c430db6f3. Independent matrix/complex geometry. This removes the simplicity and outside-port assumptions in [159](https://github.com/eliottcassidy2000/math/commit/0fa7c300847642db4588afcfd4477c9a78bbbd67) and [160](https://github.com/eliottcassidy2000/math/commit/e36f444de1e518fcac005f2c5998d459d902ff9e), and gives an entire nodal spectrum, not only the top port.

Let I=[-a,a] with 0<a<pi and A the (K+1)-square Toeplitz interval Gram A_ij=int_I exp(i(i-j)u)du. Order its eigenvalues decreasingly, indexed r=0,...,K. Then all are simple. The corresponding eigenpolynomial has exactly K distinct unit-circle roots, none at the arc endpoints, and exactly r roots INSIDE I and K-r in its complement. This is an elementary variational nodal-inertia law for the finite model; no use of special-function recurrences is needed.

## Signed functional
Normalize eigenvalues by 2pi and set w(u)=1_I(u)-lambda. Since every nonzero polynomial has positive L² mass on both open arcs, 0<lambda<1. Eigenpolynomial P(z), z=e^(iu), satisfies
 B(P,Q)=int w P conjugate(Q)=0
for every polynomial Q of degree<=K. Crucial strict inequality: for any nonzero polynomial R,
    int w |R|² (cos u-cos a) > 0,
because the two factors have identical signs on both arcs, and zeros of R have measure zero.

If degree P<K, both Q=P and Q=zP are legal tests. They yield zero zeroth and first moments of w|P|², contradicting the strict inequality. Hence degree exactly K.

If P has root z0, write P=(z-z0)R. Set W_j=int w |R|² z^j. Testing against R and zR gives W_1=z0 W_0 and W_0=z0 W_(-1). As W_(-1)=conjugate W_1, this yields (1-|z0|²)W_0=0. If W_0=0, then W_1=0 and the strict inequality fails. Thus |z0|=1 and
    0 < Re W_1-cos a W_0 = W_0(cos(arg z0)-cos a).
No root lies at either endpoint. Its arc membership exactly equals the sign of B(R,R)=W_0.

Every eigenvalue is now simple: if its eigenspace had dimension>=2, a nonzero linear combination of its eigenpolynomials could be made to vanish at e^(ia), impossible.

## No repeated roots
If z0 were a double root, write P=(z/z0-1)² S up to a constant, t=z/z0. Set V_j=int w |S|² t^j. Tests S,t S,t² S give
 V_2=2V_1-V_0, and V_1+V_(-1)=2V_0.
For R=(t-1)S this implies
 int w |R|²=2V_0-V_1-V_(-1)=0,
 int w |R|² t=2V_1-V_2-V_0=0.
Multiplying the latter by z0 gives zero first z moment. Again contradict strict sign inequality. So all K roots are distinct.

## Exact count via inertia, not numerical root tracking
For each root z_i let R_i=P/(z-z_i). These K polynomials form a basis of degree<=K-1: evaluation at z_j vanishes for j!=i but not for j=i. They are B-orthogonal. Indeed B(zR_i,zR_j)=B(R_i,R_j) since |z|=1, but zR_i=P+z_i R_i, zR_j=P+z_j R_j and all pairings with P vanish. Hence B(R_i,R_j)=z_i conjugate(z_j) B(R_i,R_j), so the off-diagonal form is zero. On the basis P,R_1,...,R_K the form is diagonal with one zero and K nonzero real entries W_0(i). By the strict sign test above, the number of positive entries is exactly the number of roots in I. Sylvester inertia is also the number of interval Gram eigenvalues greater than the chosen eigenvalue, precisely r. This proves the theorem.

## Consequences for the bounded Andrica phase model
For r=0 all K top ports are strictly outside I, with no small-angle or genericity assumption. Thus the exact cap optimizer of 160 applies at every fixed a in (0,pi), for all sufficiently large d. Its expansion is entirely even in 1/d: the cubic inside-port term is identically absent in the single-interval TOP problem. For lower eigenstates the exact spectral rank r supplies the literal count of inside ports; the sign spectrum detects the geometry.

Roots: [signed Ferrers diagrams from CRT opposite pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md), [affine orbit Frobenius degree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-orbit-frobenius-rank-ferrers-degree.md), [MRB Poisson eta seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/mrb-poisson-exponential-cutoff-and-eta.md). The peer shifted DRT integral two-port basis retains sign and height; here a weighted interval form diagonalizes in root-deletion coordinates and the signature counts literal geometric positions. This is not RH or an actual-prime Fourier bound; it completes the finite circle model's nodal structure.
