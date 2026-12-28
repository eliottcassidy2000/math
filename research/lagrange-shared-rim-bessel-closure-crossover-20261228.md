# Rank-one shared rims have a Bessel closure crossover

Take n even and t leaf rims on the named graph C_n × K_(1,t), with the signed one-coordinate palette. Let A_(n,t) be the number of compatible increment assignments. Put phi=(1+sqrt(5))/2, kappa=2/sqrt(5), and d_t=kappa^t. As t tends to infinity, uniformly along sequences of even n>=4 with n d_t² -> 0,

    A_(n,t) = (2+o(1)) phi^(tn) I_0(n d_t),
    I_0(z) = (1/(2pi)) integral_(-pi)^pi exp(z cos(theta)) dtheta.

The lossless two-mode limit occurs when n d_t -> 0. At n d_t -> z with z finite the multiplier is 2 I_0(z), and when n d_t -> infinity still with n d_t² -> 0, the count is asymptotic to

    2 phi^(tn) exp(n d_t) / sqrt(2pi n d_t).

Thus the new effective closure variance is exponentially small in the number of rims. This resolves a crossover window, not a uniform approximation for n d_t² bounded away from zero.

## Rank-two transfer with its overlap retained

The [shared-rim transfer](https://github.com/eliottcassidy2000/math/commit/010240a071e4474124eb72557bd7a3c1e3bd8890) on the unit circle is T(theta)=exp(i theta) U^(tensor t) + exp(-i theta) (U^T)^(tensor t), with U=[[1,1],[0,1]]. The actual count is the angular average of tr(T(theta)^n).

Let u,v be the unit top left and right singular vectors of U, proportional to (phi,1) and (1,phi); their overlap is kappa. The two singular values are phi and phi^(-1), so the operator error in replacing U^(tensor t)/phi^t by u^(tensor t)(v^(tensor t))^T is exactly phi^(-2t). The normalized Hermitian transfer is therefore within 2 phi^(-2t), uniformly on the unit circle, of the rank-two matrix formed from this outer product and its adjoint. Its two nonzero eigenvalues are exactly

    d_t cos(theta) ± sqrt(1 - d_t² sin²(theta)),

as follows from their trace 2d_t cos(theta) and determinant -(1-d_t²). Hermitian eigenvalue perturbation bounds the full transfer eigenvalues by the same operator error. The remaining eigenvalues have magnitude at most 2 phi^(-2t). Their total n-power is at most 2^t (2 phi^(-2t))^n=o(1), uniformly over n>=4 as t grows.

The two large eigenvalues have log absolute values ±d_t cos(theta)+O(d_t²+phi^(-2t)); the error is O(d_t²). Raising to even n gives a uniform relative error tending to zero under the hypothesis. The angular averages of both signs are I_0(n d_t), and I_0 is at least one, so the discarded trace cannot affect the relative equivalent. Ordinary Laplace expansion at theta=0 gives the large-argument case.

The same perturbation yields the local curvature: at theta=0 the logarithm of the positive eigenvalue has second derivative -d_t+O(d_t²). To justify differentiating the error, continue both transfers to a fixed small complex disk in theta; the rank-two positive eigenvalue stays simple and separated from zero and the negative eigenvalue, and its contour resolvent is uniformly bounded because the two basis vectors become orthogonal. A resolvent perturbation bound gives uniform eigenvalue error O(phi^(-2t)) on that disk; Cauchy's estimate gives the derivative bound. This identifies the limiting variance scale and matches the Bessel-to-Gaussian expression in the intermediate window.
