# Arbitrarily many sparse harmonics: quantitative Toeplitz limit (158)

Manifest only: 000158-range-avoidance-ma-oracle, tree 7dd1e6b2677bd16590d6795c6d62ea4a9c4a28ea. Independent Fourier theory. Combine [154](https://github.com/eliottcassidy2000/math/commit/a33255ff91bdae417e1fc6d1c5bc9d3e9daf2406), [156](https://github.com/eliottcassidy2000/math/commit/f1e9c927a0aa655f5ff902913425f8e4351dced9) and [157](https://github.com/eliottcassidy2000/math/commit/3608adfe480635724b01afb1b75b6f80cb34fd05): the high-alias limit has a single exact spectral answer for ANY fixed number of harmonics.

Fix K>=1, a in (0,pi), and integer d. A bounded physical density f on the circle, 0<=f<=1, saturates [-a/d,a/d]. Require m_(jd)=0 for j=1,...,K. Let m_d^* be the infimal mass of such f. Define the (K+1)-square Hermitian Toeplitz matrix
   A_ij=int_(-a)^a exp(i(i-j)u)du, 0<=i,j<=K.
Then as d→infinity,
   d m_d^* = lambda_max(A) + O_(K,a)(d^-2).
In particular the exact limiting concealment tariff per unit marked mass is lambda_max(A)/(2a). This is a literal finite matrix structural invariant, generalizing the single harmonic arcsine and two harmonic cubic.

## Fold and rescale
The folded density g(u)=d^-1 sum f((u+2pi l)/d) has equal angle mass, cap1, lower bound 1/d on I=[-a,a], and first K coefficients zero. Conversely each such g lifts: on I allocate one occupied branch exactly 1, distribute d g-1 among the other d-1; elsewhere equal branches suffice. Thus G=d g must satisfy 1_I<=G<=d and vanish in modes 1..K, with objective d m_d^*=int G.

For any feasible G the positive measure (G-1_I)du has Toeplitz moment matrix M I_(K+1)-A, where M=int G. Positivity demands M>=lambda_max(A). Conversely at M=lambda_max(A) this matrix is PSD and Toeplitz; the standard truncated trigonometric moment theorem supplies a positive finite measure mu with those moments. For completeness, PSD means its moment functional is nonnegative on every squared polynomial of degree <=K; by Fejer-Riesz factorization this includes every nonnegative real trigonometric polynomial of degree <=K. The finite positive moment cone is closed on fixed mass (compactness of probability measures on the circle), hence separation yields a representing positive measure. This argument does not require absolute continuity. Its mass R=M-2a is fixed.

## Quantitative finite-cap recovery
Convolve mu with the normalized uniform density on [-eps,eps], eps=(R+1)/d. The resulting density is nonnegative, bounded by R/(2eps)<=d/2, mass R, with Fourier coefficient muhat_j sinc(j eps). The missing coefficients are c_j=muhat_j(1-sinc(j eps)), O_(K,a)(d^-2), since K fixed. Add the nonnegative trigonometric density
   q(u)=[delta+2 Re sum_(j=1)^K c_j exp(iju)]/(2pi),
   delta=2 sum_(j=1)^K |c_j|.
It supplies exactly the missing signed coefficients, increases mass by delta=O(d^-2), and has sup norm O(d^-2). Adding 1_I leaves total density <=d for all sufficiently large d. Thus the spectral lower bound is achieved up to O(d^-2), proving the theorem.

## Narrow-angle expansion
Let n=K+1. A_ij=2a-(i-j)^2 a³/3+O_K(a⁵). The top eigenvalue of A/(2a) is a simple perturbation of n, with uniform eigenvector. The first correction is its Rayleigh quotient:
   lambda_max(A)/(2a)=n - n(n²-1)a²/36 + O_K(a⁴),
because sum_(i,j)(i-j)^2/n=n(n²-1)/6. For K=1 the exact ratio is 1+sin(a)/a, as in 156. For K=2 it agrees with the large-d cubic limit from 157; either route is a finite spectral calculation. The two limits d→infinity and a→0 are kept separate.

Roots: [Lonely Runner PSD Fourier dual](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/07-reflections/lrc14-toeplitz-psd-fourier-dual-codex-s157.md), [common phase cover wheel obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-collar-diameter-and-common-wheel-obstruction.md), [entropy phase lock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/entropy-threshold-lattice-phase-lock.md). Peer Andrica phase bank was a sufficient positive-semidefinite test. Here that matrix criterion becomes asymptotically complete after the named folded cap weakens, with a quantitative finite-cap construction. It remains a relaxation, not a proof of the needed arithmetic bounds on actual primes.
