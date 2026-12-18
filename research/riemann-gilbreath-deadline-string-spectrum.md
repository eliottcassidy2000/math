# The Gilbreath deadline channel is a vibrating string with endpoint masses

The [finite Jacobi spectrum](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md) expresses the inverse correlation matrix in an orthonormal basis. In conditional-expectation coordinates, it has a simpler invariant: a weighted path energy. For the [continuum optimal prior](https://github.com/eliottcassidy2000/math/blob/7bb1675c9f0d5c87a638599922ec2b3d1c2d992b/research/riemann-gilbreath-deadline-log-geodesics.md#continuum-channel-and-its-unique-maximizing-prior) the same energy is that of a uniform string with two different endpoint masses. This concerns correlations under a synthetic suffix law, not correlations of prime gaps.

## Finite weighted path, for every positive prior

Use masses q_1<...<q_m and q_0=0. Let r_j=q_j-q_(j-1), R_j=sum_(i>=j) pi_i/q_i, and let u_i be the conditional expectation of a function g of the output interval given deadline i. Thus q_i u_i=sum_(j<=i) r_j g_j. The output and input squared norms differ by exactly
```
sum_j r_j R_j g_j^2 - sum_i pi_i u_i^2
  = sum_(j>=2) [R_j q_j q_(j-1)/r_j] (u_j-u_(j-1))^2.
```
Indeed, for a>b, expand (a u-b v)^2/(a-b) as a u^2-b v^2+ab(u-v)^2/(a-b). Put a=q_j, b=q_(j-1) and telescope the first two terms using q_j(R_j-R_(j+1))=pi_j. Consequently, in the input norm the inverse squared-correlation operator is identity plus the weighted nearest-neighbor Laplacian. This is an exact graph Dirichlet energy, not just an analogy with a tridiagonal matrix.

## Continuum phase equation at the capacity prior

Put a=e-1, let the log span be L>0, and drop the common normalization 1/(e+L). The input measure is Lebesgue measure plus an atom of mass a at 0 and an atom of mass 1 at L. The output measure is dy plus e times a unit mass at 0. For an output function g, write
```
u(t) = exp(-t)g(0) + integral_0^t exp(y-t)g(y) dy.
```
Then g=u'+u almost everywhere on (0,L), with separate atom g(0)=u(0). The correspondence is onto H^1(0,L); the atom is not constrained to match the interior trace of g. Expanding the output norm and integrating 2u'u identifies
```
||g||_output^2 - ||u||_input^2 = integral_0^L |u'|^2.
```
Thus the squared singular values are 1/(1+lambda), where lambda is a generalized eigenvalue of the energy integral |u'|^2 with the input squared norm as mass form. To see completeness, the map from H^1 with norm given by their sum into the mass space is compact: bounded H^1 functions on a finite interval are uniformly bounded and equicontinuous, including the two endpoint readings. The compact self-adjoint eigenproblem for the squared singular values is therefore exactly this weak energy eigenproblem. Integration by parts gives
```
-u'' = lambda u,   -u'(0) = a lambda u(0),   u'(L) = lambda u(L).
```
The zero mode is constant. For k=sqrt(lambda)>0 the left boundary gives u(t) proportional to cos(kt)-a k sin(kt). The right boundary then gives the phase equation
```
k L + atan(a k) + atan(k) = n pi,  n=1,2,...
```
The left side is strictly increasing from zero to infinity, so this lists all nonconstant modes without a determinant or an optimization over contrasts.

At L=1 the first three squared correlations are about 0.422422, 0.072541, and 0.022954. For a vanishing span, the leading squared correlation is asymptotic to (1-1/e)L, while at any fixed mode n>=2 it is asymptotic to L^2/[(n-1)pi]^2. For the first asymptotic, k tends to infinity and the two arctangents sum to pi-(1+1/a)/k+O(k^-3). For the later modes, kL tends to (n-1)pi. Therefore retaining the leading mode at short span does not approximate the entire spectrum by a rescaling: the two endpoint masses support one larger nonconstant mode.

This is the spectral extension of the [log-grid geometry and finite selection](https://github.com/eliottcassidy2000/abstract-structures/blob/0048a5fce2b26cf5ad731854373db9d00b89355b/abstract-concepts/gilbreath-deadline-log-spacing-sharp-monge.md). It gives a different readout from the [all-prior output compression](https://github.com/eliottcassidy2000/math/blob/7950b51b143483a14bbac97cb564f79259378c62/research/gilbreath-deadline-output-uniform-prior-compression.md) and [Wasserstein stability near capacity](https://github.com/eliottcassidy2000/math/blob/8225c17ace1db4cf29759d24894fd959bbec239f/research/littlewood-gilbreath-continuum-deadline-prior-stability.md).

## A tilted or nonoptimal continuum prior

The string identity is not restricted to the uniform optimum. Suppose the output has atom b at 0 and a positive smooth density f on (0,L). When the input has a density and only endpoint atoms, inversion gives input atom b-f(0) at 0, density f-f' in the interior, and atom f(L) at L. Whenever these are nonnegative, the same integration by parts gives exactly
```
||g||_output^2 - ||u||_input^2 = integral_0^L f |u'|^2.
```
Thus the weighted string has stiffness f, interior mass density f-f', and endpoint masses b-f(0) and f(L). The weak spectral equation is -(f u')'=lambda (f-f')u, with outward flux equal to lambda times the respective endpoint mass and value. This applies directly to [Heraclitus's mean-deadline constrained optimum](https://github.com/eliottcassidy2000/math/blob/e13d965c49298aff5f4371d81fa48a46a67b6d4c/research/heraclitus-gilbreath-deadline-sharp-mesh-and-monge-menu.md) whenever its output is a positive exponential f proportional to exp(-beta t): the bulk eigen-equation reduces to -u''+beta u'=lambda (1+beta)u. For the unpenalized output, beta=0 gives the scalar phase law above.
