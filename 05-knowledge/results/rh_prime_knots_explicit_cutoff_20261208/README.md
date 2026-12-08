# A finite cutoff for the three prime-knot families

This makes the [positive two-by-two margin](../rh_torus_outgoing_prime_knots_20261208/README.md) effective, and reconciles the decimal digit-powers and divisor-shape analogies in the archive. The analytic input is the ordinary RH theorem certified by [Lean FRO and Mathlib](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/), together with [Schoenfeld's explicit theta bound](https://electronicsandbooks.com/edt/manual/Magazine/M/Mathematics%20of%20Computation/1960-2002/pdf/1976_v030_n134/2005976.pdf) under RH. This proves the specified signs, not a new independent proof of RH.

For r=5/4 put W(u)=(1-u/r)_+−r(1-u)_+, P_r(X)=sum_p (log p)W(p/X), and U(X)=1/4 sum_(c=1,4,5,20) c^(-1/2)P_r(cX). We obtain explicit all-real bounds:

    U(X) > 0.0006 sqrt(X)  whenever X >= 10^13,
    U(X) > 0.0030 sqrt(X)  whenever X >= 10^21.

In particular the three outgoing families 4p/5, 4p/25, p/25 all have the positive sign past the stated height. The first bound already certifies all three whenever p>=25·10^13. These cutoffs are sufficient, not claimed minimal. We do not assert positivity at every smaller knot.

## 1. From an asymptotic margin to a finite certificate

Let Y=rX. The previous two-zero interval calculation gives the normalized positive margin >0.00308498 once the explicit formula remainder and prime-power terms are separated. To quantify the separation, use

    S_r(X)=sum_n Lambda(n) W(n/X),  S_r(X)−P_r(X)=sum_(k>=2) Q_k(X),
    Q_k(X)=sum_p (log p) W(p^k/X).

The full Lambda read has a remainder bounded by 0.5+9/X after extraction of its zero terms. For this, integrate the usual von Mangoldt explicit formula from 1 to x. Its nonzero non-prime terms besides the pole and zero sum are −(x−1)log(2pi) and the integral of −(1/2)log(1−t^(-2)), which is between 0 and log 2. The integration constant from the zero terms is bounded in absolute value by sum |rho|^(-2)<0.046192 on RH. Consequently the integrated formula divided by x differs from its pole and zero terms by −log(2pi)+E(x)/x with |E(x)|<4. Combining the two ramps gives the stated bound, since (r−1)log(2pi)<0.5 and 4(r+1/r)<9.

The deterministic part of Q_k is X^(1/k) M_r(1/k)/k, where M_r(s)=(r^s−r)/(s(s+1)). **It is negative for every k>=2.** For the lower bound keep the full beneficial square term and do not charge the negative cube or fourth-power main terms as errors. Bound their deviations only.

Under RH Schoenfeld gives |theta(t)−t| <= sqrt(t)(log t)^2/(8pi) for t>=599. Below 599 we can use the crude uniform bound 5000 for that error. For k=2,3,4 and X>=599^k, Stieltjes integration by parts, using the slopes 0.45 and −0.8 of W, gives the following upper bound for |Q_k−X^(1/k)M_r(1/k)/k|:

    (2250·599^k)/X
    + [log²(Y)/(8pi k²)] [k/(k+1/2)] X^(1/(2k))
        [0.45 + 0.8(r^(1+1/(2k))−1)].

For the first term, integrate the bound 5000 against the derivative on t<599; for the second use log t<=log(Y)/k and integrate t^(k−1/2) on the two remaining parts of the ramp. Keeping the integral rather than its maximum matters at the cutoff.

For k>=5 use |W|<=1/4 and theta(t)<=1.1t for all t. For t>=599 the latter follows from Schoenfeld and the decrease of log²(t)/sqrt(t) on that range. Below 599 the replay checks each prime knot p: the product of primes <=p is less than (27/10)^p < e^p. Between prime knots theta is constant. Thus

    sum_(k>=5)|Q_k(X)| <= (11/40)[sum_(k=5..8) Y^(1/k)
                               + (log Y/log 2)Y^(1/9)].

This separates the few low exponents and bounds the whole remaining tail rather than trying to enumerate primes up to X.

Divide all errors by sqrt(X) and average the resulting bounds at X,4X,5X,20X. Each term is decreasing for X>=10^13: the only non-power factors are log^j(rX) for j<=2 times decaying powers of X. The replay uses outward-rounded fixed-point intervals for the cutoff evaluations. It bounds the averaged error by 0.002421 at 10^13 and 0.000057 at 10^21. Subtract these from 0.00308498 to obtain the two displayed bounds. The floating-point display is not used in the sign decision inside the replay.

## 2. The two digit-power nines: a finite trapping certificate, not a prime theorem

The [digit-cube replay](https://github.com/eliottcassidy2000/math/commit/2504accaa8727a1a56f7a7bc3989b76930077b58) and the [square-digit Gaussian fixed-point work](https://github.com/eliottcassidy2000/math/commit/f894e243ee6914d50fc7d53bfc6dd1679bafd121) distinguish two nines. For positive decimal integers, squaring digits has **nine periodic points**, one fixed point 1 and the eight-cycle 4→16→37→58→89→145→42→20→4. Cubing digits has **nine cycles** of lengths 1,2,3, with fifteen periodic points in total. Nine of those fifteen are 1 mod 9. The two statements are not interchangeable.

The elementary stopping rule is the reusable part. A k-digit input has output at most 81k for squaring or 729k for cubing. The first bound puts all eventual orbits into [1,243]; the second first takes them to [1,2916], whose images lie in [1,2188], as in the archived replay. Those intervals are forward closed, so finite cycle enumeration is exhaustive. The prime sign problem has no analogous finite invariant set of prime labels. What replaces it here is a finite collection of checked low terms **with a decreasing, explicit all-height error bound**. A long list of positive prime knots without that tail bound would not certify the result.

## 3. One repeated prime and two distinct ones: exact logarithmic cancellation

The [audited F=alpha S+beta U and p²qr crossover](https://github.com/eliottcassidy2000/math/commit/99181f1707aff5f8323e21f1cfa86527a3413af1) distinguishes true sign crossings from returns to a tie in a finite prefix. The new exact bridge is different from claiming that p²qr contributes a term in the explicit formula. For distinct primes p,q,r, in the formal Dirichlet expansion of log zeta the coefficient at n=p²qr is zero, and one can see all four cancellations individually.

Write log zeta = sum_(j>=1)(−1)^(j+1)(zeta−1)^j/j, valid first far enough to the right. For a fixed n, the coefficient in (zeta−1)^j counts ordered factorizations into j nonunit factors. When n=p²qr, allowing unit slots gives binom(j+1,2)j² distributions (one repeated exponent and two single exponents). Inclusion–exclusion to forbid unit slots yields the four counts 1,10,21,12. Thus

    1 − 10/2 + 21/3 − 12/4 = 0.

In contrast p³ contributes 1−2/2+1/3=1/3, and p² contributes 1−1/2=1/2. This is a literal marked-repeated-prime calculation behind why log zeta keeps prime powers while mixed divisor shapes disappear. In the prime-area sign the p² contribution is the positive square bias **after subtraction**, while cubes and higher powers need an explicit remainder accounting. The finite cutoff above makes that accounting exact without turning the divisor crossover or the digit cycles into an independent RH argument.
