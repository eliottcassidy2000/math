# An explicit quintic-wheel sign test equivalent to RH for 50.a3

Read the [quintic wheel factorization](https://github.com/eliottcassidy2000/math/blob/ba0bbb466e68c38acaa35b989cfe9d2d276d0321/research/hadamard_gilbreath_quintic_wheel_regularized_elliptic_euler_product_20261214.md) and [conductor-50 minimal model](https://github.com/eliottcassidy2000/math/blob/4385212b30b9a864cd44cb051e417a72addc934e/research/hadamard_gilbreath_quintic_wheel_rank_zero_abel_exponent_20261214.md). Let W_p be the missed value count of x^4(x+1) modulo p>5. Define
```
A_p = 30 W_p - 11p + 4 + 24[p=1 mod 5] - 15 eta_p,
T(X) = sum_{5<p<=X} A_p log(p) (log(X/p))^128 / 128!.
```
Here eta_p is the branch-root bit of the quintic calculation. Thus A_p=a_p for E=50.a3. **RH for L(E,s), in arithmetic normalization with center 1, is equivalent to T(X)>=0 for all sufficiently large real X.** This is a criterion, not a proof of the sign.

## Why RH gives a positive bias

For any integer k>=2, apply the usual logarithmic Riesz kernel X^s/s^(k+1) to -L'/L(E,s), initially on Re(s)>3/2. Under RH, shift to Re(s)=1/2, staying clear of zeros on the horizontal sides. The residue at a nontrivial zero rho is -X^rho/rho^(k+1), with multiplicity. There are no other poles crossed. Absolute convergence of the residue sum follows from the standard order-one zero counting bound; the remaining integral is O_k(X^1/2), since the logarithmic derivative grows at most polynomially in log|Im(s)| on this fixed line away from the zeros. Excluding p<=5 changes the smoothed sum by only polylogarithmic error. All prime powers of exponent at least three contribute o(X), by Hasse and the O(X^(1/m)) number of possible primes at exponent m.

The exponent-two term, however, is -X/2+o(X). Indeed [Sato–Tate](https://arxiv.org/abs/0912.1054) gives mean 1 for a_p^2/p. The prime-square trace is a_p^2-2p. The prime number theorem and partial summation give sum_{p^2<=t}(a_p^2-2p)log p=-t/2+o(t). Convolution with the kernel (log(X/t))^(k-1)/(k-1)! times dt/t retains the coefficient -1/2. Hence the prime-only weight is
```
T_k(X)/X = 1/2 - sum_rho X^(rho-1)/rho^(k+1) + o(1).
```

## An explicit sufficiently strong smoothing order

For [50.a3](https://www.lmfdb.org/EllipticCurve/Q/50/a/3) the central Mellin formula and the first newform coefficients give L(E,1)>0.57 as in the rank-zero note. Write c=2 pi/sqrt(50)>0.85, q=exp(-c)<0.42. Along the line Re(s)=1, the functional-equation split at y=1 bounds the derivative of the completed Mellin integral by
```
2 integral_1^infty |f(i y/sqrt(50))| log y dy
 <= 2 sum_{n>=1} n^2 integral_1^infty exp(-c n y)(y-1) dy
 = 2 q/(c^2(1-q)) < 2.1.
```
Since Lambda(1)=(sqrt(50)/(2 pi)) L(E,1)>0.62, there is no central-line zero with |Im rho|<=1/4. Under RH the centered Hadamard product, paired in ±imaginary parts, gives sum_rho |rho|^(-2)=Lambda'/Lambda(2) (Lambda even about 1). The archimedean contribution is less than 1; the Euler contribution in absolute value is at most 2 sum_{n>=2} log(n)/n^(3/2)<10 by an integral bound. Therefore with k=128 the total oscillating term is bounded by
```
11 (1+1/16)^(-127/2) < 1/2.
```
This proves eventual strict positivity under RH.

## Why positivity rules out every off-line zero

The Mellin transform int_1^infty T_k(X) X^(-s-1) dX is D(s)/s^(k+1), with D(s)=sum_{p>5} a_p log(p)/p^s at first for Re(s)>3/2. In Re(s)>1, D(s)=-L'/L(E,s) minus a holomorphic prime-power series (and the finite bad-prime local corrections). Thus an off-line zero to the right of 1 would give a pole, so the convergence abscissa of this transform is greater than 1. After deleting the bounded initial interval, an eventually nonnegative integrand must have a real singularity at its convergence abscissa by Landau's theorem for Mellin transforms. In this region the only possible real singularities are poles from real zeros. Their residues are strictly negative, whereas the deleted-prefix transform of a nonnegative function cannot tend to minus infinity as the real axis approaches its abscissa from above. Contradiction. The functional equation then rules out zeros to the left as well.

The signed trace can also be decoded from a single unmarked p-square wheel count, via [Ramanujan's quotient-and-remainder formula](https://github.com/eliottcassidy2000/math/blob/5c9285aa4e2328873380d88a5910595d82818dfd/research/gilbreath_quintic_prime_power_wheel_single_trace_read_20261214.md). Thus the test is entirely on integer wheel data. It does not assert eventual positivity, general GRH, or consecutive-prime occurrence.
