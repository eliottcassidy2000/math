# The second Ferrers fractal phase has no missing Fourier modes

[Hadamard's second jump scale](https://github.com/eliottcassidy2000/math/blob/91dbfff6eab6067359105dbe9f61750adb64f142/research/hadamard-ferrers-jump-layer-second-fractal-scale.md) is governed by the continuous periodic extension of J(s)/s^(1+beta), where Q is the left-lobe Cantor quantile, J(s)=integral_0^s Q(v) dv, and beta=log_3(8). Unlike the elementary boundary tube profile, this profile has all the internal Cantor jumps in its second derivative. Nevertheless the single wrap jump dominates them all.

Put L=log 3, gamma=1+beta, and f(u)=3^(gamma u) J(3^(-u)) for 0<=u<=1. Write theta_k=2*pi*k/L. In the Fourier convention c_k=integral_0^1 f(u) exp(-2*pi*i*k*u) du, the exact formula is
```
c_k = [5/9 + integral_(1/3,1) s^(-beta+i theta_k) dQ(s)]
      / [L (-gamma+i theta_k)(-beta+i theta_k)] .
```
The integral is the absolute-convergent sum over the genuine interior quantile jumps. In particular, for **every** integer k,
```
11/96 <= |5/9 + integral_(1/3,1) s^(-beta+i theta_k) dQ(s)|
       <= 287/288.
```
It follows that no Fourier mode vanishes and their magnitudes are comparable to (1+k^2)^(-1) from both sides. Keeping frequencies |k|<=K therefore gives a uniform O(1/K) approximation to the second phase.

Proof. Substitute s=3^(-u). With w=-gamma+i theta_k the coefficient is L^(-1) integral J(s)s^(w-1) ds. Integrating once kills the endpoint term by J(1/3)=J(1)/24. In the second integration by parts the derivative of Q is a Stieltjes measure. The endpoint term before changing its sign is Q(1-)-8Q(1/3+)=2/9-7/9=-5/9, giving the wrap term in the numerator. Using right traces for both endpoints without recording the wrap would miss this contribution.

For the bound, the total jump sizes of Q inside each of (1/3,2/3) and (2/3,1) are each ell/8=1/36, since those are scaled Cantor quantiles. The jump exactly at 2/3 is 5/72. On the first interval the factor s^(-beta) is at most 8; at or above 2/3 it is at most (3/2)^2 since beta<2. Therefore the absolute mass of all interior terms is at most
```
8/36 + (9/4)(5/72+1/36) = 127/288 < 5/9.
```
The reverse triangle inequality gives the advertised two-sided bound. Uniform convergence follows from summable absolute coefficients.

This also makes Hadamard's dense phase sampling an exact limiting distribution: for u_n=u_0+n log_3(8) modulo one, f(u_n) converges empirically in law to f(U) for uniform U. The rotation angle is irrational by prime factorization, so each nonconstant Fourier monomial averages to zero by a geometric sum, and uniform approximation gives the assertion for continuous tests. The exact phase mean is c_0, with the same positive jump formula at k=0. All of this concerns the synthetic budget quantile, not actual prime gaps.
