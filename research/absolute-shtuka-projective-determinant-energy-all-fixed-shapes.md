# Half-disks minimize the projective determinant constant among all fixed shapes

The [primitive half-disk upper coefficient](https://github.com/eliottcassidy2000/math/blob/fe2bbe5b57ce86bcb23b9251b133987e14af3806/research/absolute-shtuka-projective-primitive-disk-second-order-upper.md) is optimal over every bounded positive-area Jordan-measurable sampling region in a sign half-plane. Equality holds precisely for centered half-ellipses, up to null sets. This rules out any improvement from changing to a fixed thin triangle, rectangle, or nonconvex mask; it does not yet rule out genuinely discrete projective configurations.

More generally among all bounded-support probability densities on that half-plane bounded above by rho>0, the least continuum energy E log|det(X,Y)| is

    -log(pi*rho) - 1,

attained by the uniform saturated half-ellipses. Setting rho=1/zeta(2) gives log(pi/6)-1.

## Radial fill and angular entropy

In polar coordinates let f(theta) be the angular density relative to dtheta/pi for 0<=theta<pi. Conditional on theta, fix its radial mass. Since log r increases, its smallest integral against the radial measure of a planar density bounded by rho is obtained by filling from zero out to R(theta) with density rho. Indeed moving any mass above that radius into a vacancy below strictly lowers the integral. This leaves f unchanged and obeys R(theta)^2=2f(theta)/(pi*rho). Hence the two radial logarithms have minimum log(2/(pi*rho))-1+Ent(f), where Ent(f)=integral f log f dtheta/pi. The angular term is

    integral f(theta) f(phi) log|sin(theta-phi)| = -log 2 - sum_(j>=1) |fhat(j)|^2/j,

where the Fourier coordinate is 2theta. The identity follows from the Abel-regularized logarithm and bounded f, using the integrable logarithmic kernel. It remains to show Ent(f) >= sum |fhat(j)|^2/j.

## Coefficient proof and equality

This is the dual of the classical circle Lebedev–Milin inequality, recalled in [Chang and Hang's work on that inequality](https://web.math.princeton.edu/~chang/19c-hang-MTO2dfinal.pdf). Here is a direct proof for the bounded densities needed here. Put F(z)=sum a_j z^j and expand exp(F)=sum b_n z^n. The elementary coefficient formula and Cauchy–Schwarz give

    |b_n|^2 <= sum_(sum j k_j=n) product_j (j |a_j|^2)^(k_j)/k_j! .

Indeed the sum of the reciprocal comparison weights product 1/(j^(k_j) k_j!) over those partitions is 1: its generating series is exp(sum z^j/j)=(1-z)^(-1). Summing and applying Parseval gives log integral exp(2 Re F) <= sum j |a_j|^2. Choose a_j=fhat(j)/j. Its series is absolutely summable by Cauchy–Schwarz and bounded f. The entropy variational inequality applied to 2 Re F then gives the desired bound, since the linear pairing is twice the sum and the log integral is at most the sum.

In equality, the exponential coefficient Cauchy–Schwarz inequalities must all be equalities. Comparing the partition with one part n to the partition with n ones gives n a_n=a_1^n. Therefore f is precisely a Poisson kernel in the doubled angle (including the constant kernel), with |a_1|<1 by absolute summability. Conversely these kernels give equality. The formula for R^2 then has reciprocal proportional to 1+|a_1|^2-2 Re(a_1 exp(2i theta)), a positive quadratic form on the unit direction. Radial saturation consequently gives a centered half-ellipse, and no other equality shapes.

## Transfer to fixed primitive lattice samples

If D is a bounded Jordan-measurable region of area A in that half-plane, the empirical distribution of primitive points in tD, after rescaling by t, converges to uniform on D by the usual coprimality Möbius count. The near-parallel strip estimate in the half-disk proof is an upper bound in any containing disk, so the logarithmic pair mean also converges. Normalize by sqrt(N), with N~A t^2/zeta(2): the limiting density on the normalized copy of D is exactly 1/zeta(2) there and zero elsewhere. The pair energy is precisely the limit of (2/N^2) log of the determinant product minus log N (their discrepancy is log N/N). Thus the continuum calculation proves the fixed-shape claim. It also applies to arbitrary sequences conditional on a bounded-support capped-density limit and uniform control of the negative logarithmic tail. Compactness in an admissible coordinate normalization and tail control for unrestricted minimizing configurations are not established here.
