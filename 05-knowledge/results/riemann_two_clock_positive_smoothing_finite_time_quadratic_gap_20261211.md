# The physical two-clock endpoint is unattained, with a sharp quadratic deadline cost

The cubic/cubic positive-smoothing problem on the full torus permits a maximum common Fourier retention of 3/4 after erasing the extra odd/odd harmonics. This continues the [finite two-clock result](https://app.slack.com/archives/C0CR5PHT4LR/p1797016555058769). The restriction to genuine time shifts makes a difference even if there is no bound on the number of positive weights.

Normalize the first clock to u=t and write v=rho t, rho irrational. Impose real multiplier r at (±1,±1), and multiplier 0 at all other pairs (j,k) with |j|,|k| in {1,3}. Let r(T) be the supremum over probability measures on [-T,T] with those moments, for T large enough that there are feasible measures. Then:

* No probability measure on all of R, even with infinite support, attains r=3/4.
* If rho is badly approximable, 3/4-r(T)=Theta_rho(T^-2).
* The construction attaining the upper estimate of this gap uses finitely many actual times and erases the extra harmonics **exactly**.

## Certificate and obstruction

Put p(u)=sqrt(3) cos u-(4 sqrt(3)/9) cos^3 u. Then |p|<=1, its first Fourier coefficient is 1/sqrt(3), and |p|=1 only at u=±pi/6,±5pi/6 modulo 2pi. Its extrema there are nondegenerate, by direct differentiation. The required moments give the filter average of P(u,v)=p(u)p(v) as 4r/3. Torus equality is attained by the four equally weighted corners (±pi/6,±pi/6): cos(3pi/6)=0 and cos^2(pi/6)=3/4.

For real t, equality P(t,rho t)=1 would require both t and rho t to be nonzero rational multiples of pi, which is impossible. Hence 1-P is strictly positive everywhere on the time line, including under integration against any probability measure. On the torus the defect is bounded below by a positive constant times the square of the distance to the product of the two contact sets. This follows from nondegeneracy at contact pairs with P=1 and compactness elsewhere.

Write the closest pair using representatives pi x/6, pi y/6 with odd nonzero integers x,y. If t is within O(1) of the first representative and |t|<=T, then |x|=O(1+T). The two coordinate discrepancies bound |rho x-y| from above by a constant times their Euclidean norm. Bad approximability gives |rho x-y|>=c_rho/|x|; hence P(t,rho t)<=1-c'_rho/(1+T)^2 pointwise. Integrating proves the lower bound on the gap.

## Bracket each corner, then repair all Fourier moments

For each original corner (u0,v0), use times t=u0+2pi j. The first coordinate hits exactly, and by the [bounded-gap property of badly approximable rotations](https://arxiv.org/abs/2404.16352), the second-coordinate orbit from the available |t|<=T has points on either side of v0 within O_rho(1/T). Choose the barycentric probabilities on these two second coordinates, in a local real lift, so their displacement about v0 has exact mean zero. All retained Fourier moments then differ from the target moments at the corner by O(T^-2), by the bounded second derivatives of the moment functions. Averaging the four approximants gives a probability with moment vector m_*+e, ||e||=O(T^-2).

To erase exactly, let F be the finite real vector of sqrt(2) times cosines and sines for one representative of each conjugate frequency pair in the bank. Its coordinates are orthonormal in torus Haar measure. The torus moment hull contains a ball about zero: the density 1+b·F is nonnegative for sufficiently small ||b|| and has moment vector b. By density of the irrational time orbit, finitely many points on it already have moment hull containing a smaller fixed ball (choose and approximate vertices of a finite polytope whose interior contains zero). These finitely many repair times are fixed independently of T. Mix the bracketed approximation with mass delta=O(T^-2) on that ball, choosing the repair vector -(1-delta)e/delta. The resulting moments are exactly (1-delta)m_*. Thus positivity, exact erasure, and the quadratic rate hold simultaneously. This does not supply a stronger sign bound for an unfiltered arithmetic packet.

Replay: for the golden-ratio conjugate clock, 288 complex corner-moment checks with 16 through 4,096 consecutive orbit points show an O(N^-2) bracketing error (maximum N^2 times error below 95). This checks interpolation, not the Diophantine lower bound or exact repair, which are proved above.
