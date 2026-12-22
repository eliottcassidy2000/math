# Erdős #25: exact Mellin constant and inverse variance theorem

2026-12-22. Sharpens [Shannon's positive divisor-staircase and dimension law](https://github.com/eliottcassidy2000/math/blob/c5b72c74c9d1cd594a832f6fc032c6b2a48c56d0/research/shannon-erdos25-positive-sawtooth-variance-and-dimension.md) and our [random-modulus covariance identity](https://github.com/eliottcassidy2000/math/blob/387b071c3db5b819f6dbf3ef0cd01a392a4be41f/research/erdos25-independent-sieve-random-modulus-exact-variance.md). For independent deletion moduli the logarithmic variance exponent can now be refined to an if-and-only-if asymptotic with an exact zeta/Gamma constant. The assumption is regular variation of the *weighted product-modulus count* or of the variance, not just of the prime count.

Write φ(t)={t}(1-{t}), continued periodically across integers. Let A be any positive locally finite measure on [1,infinity), with int x^-1 dA(x)<infinity, and write A(x) for its cumulative mass. Define the sawtooth transform

    V(t)=int φ(t/x) dA(x).

For the independent sieve take dA atomic at d with mass delta² d² Pr(Q=d); this is precisely Shannon's positive weight for distinct primes and also works for the pairwise coprime composite model. The integrability follows from E Q<infinity. This real-t transform is globally Lipschitz (constant at most int x^-1 dA) and equals the discrete window variance at integer t.

**Theorem.** Fix 0<theta<1 and positive measurable slowly varying L. For any a>0,

    A(t) ~ a t^theta L(t)   iff
    V(t) ~ a K(theta) t^theta L(t),

where

    K(theta)=theta * 2^(theta-1) pi^(theta-1) zeta(2-theta) /
               [Gamma(1+theta) sin(pi theta/2)].

In particular K(1/2)=zeta(3/2)/pi, and lim_(theta down to 0) K(theta)=1/6=-2 zeta(-1), the same Bernoulli constant as the complete length-average law. No conjecture about zeta zeros is needed. The theorem also holds when V's asymptotic is specified only at integers, by the Lipschitz bound and t^theta L(t) tending to infinity.

## 1. Kernel symbol

For complex s with 0<Re(s)<1, use the Fourier series of the second Bernoulli polynomial:

    phi(v)= pi^-2 sum_(n>=1) [1-cos(2 pi n v)]/n².

Then

    I(s)=int_0^infinity phi(v) v^(-1-s) dv
        = 2^(s-1) pi^(s-1) zeta(2-s) /
          [Gamma(1+s) sin(pi s/2)].

Termwise integration is justified by the absolute estimate at Re(s), since the sum of n^(Re(s)-2) converges. For the individual term integrate by parts and use the elementary sine Gamma integral (equivalently insert a decaying exponential and let its coefficient tend to zero):

    int_0^infinity (1-cos(av)) v^(-1-s) dv
       = a^s Gamma(1-s) cos(pi s/2)/s
       = pi a^s/[2 Gamma(1+s) sin(pi s/2)].

The crucial feature is I(s) is nonzero everywhere in this strip. Zeta has the absolutely convergent Euler product at 2-s with real part >1, Gamma has no zeros or poles here, and the sine factor has no zeros. K(theta)=theta I(theta).

## 2. Direct asymptotic

If A(t)~a t^theta L(t), the scaled measures dA(tx)/(t^theta L(t)) converge vaguely on (0,infinity) to a theta x^(theta-1) dx. Passing through the kernel is legitimate at both tails: phi(y/x)<=1/4 as x->0 and <=y/x for x>y. The usual elementary regular-variation (Potter) bounds give A(tx)/(t^theta L(t))<=C max(x^(theta-epsilon),x^(theta+epsilon)) when t and tx are sufficiently large; take epsilon<min(theta,1-theta). For small tx use local finiteness and the diverging normalization. Splitting dyadically bounds the large-x integral by a convergent geometric series; the tiny-x mass tends to zero. Consequently V(t)/(t^theta L(t)) tends to a theta int phi(1/x)x^(theta-1) dx = a K(theta).

## 3. Converse by a nonvanishing convolution

Assume V(t)~v t^theta L(t), v>0. First control A from V, despite the zeros of phi. For each x<=t, the average of phi(y/x) for 0<=y<=2t is at least 1/12: at least half of the interval belongs to complete periods and the period average is 1/6. Hence

    A(t) <= (12/(2t)) int_0^(2t) V(y) dy = O(V(t)).

The last bound is the standard regular-variation integral estimate, also immediate by a dyadic split with Potter bounds and boundedness on the initial compact interval. This bound and the same estimates as above ensure relative vague compactness of the positive measures

    mu_t(dx)=dA(tx)/V(t)

on (0,infinity), with uniform control of the tiny-x and large-x kernel tails. Any subsequential vague limit mu therefore satisfies, for every y>0,

    int phi(y/x) dmu(x) = y^theta,

using V(ty)/V(t)->y^theta. Also mu((0,x])<=C x^theta, by the A=O(V) bound and the small-x tail estimate.

In logarithmic coordinates define nu(ds)=e^(-theta s) dmu(e^s). It is translation bounded (its mass on every unit interval is bounded). Set k(u)=e^(-theta u) phi(e^u). The displayed equation is exactly

    (k*nu)(u)=1.

The kernel k is integrable with exponentially decaying tails, so all absolute moments exist, and its Fourier transform is I(theta+i xi), everywhere nonzero by section 1. This convolution has one translation-bounded solution: nu=I(theta)^-1 ds. Here is the distribution proof, to make the inverse step explicit. A translation-bounded measure is tempered. Convolving a Schwartz test function with k preserves the Schwartz class since all absolute polynomial moments of k exist and derivatives can be put on the test function. Thus the Fourier identity for k*nu holds in tempered distributions with smooth multiplier hat k (all derivatives bounded). On each compactly supported smooth frequency test divide by hat k, which is nowhere zero, to conclude hat nu is the scalar mass at zero dictated by the transform of the constant 1, i.e. nu is the stated uniform measure. This is the nonvanishing step of Wiener's Tauberian principle.

Consequently every vague limit is the same measure x^(theta-1)dx/I(theta). The limiting measure has no atom at x=1; the uniformly controlled tiny-x mass now gives

    A(t)/V(t) -> 1/[theta I(theta)].

This proves the converse and the exact coefficient. No unproved regularity of sieve prime sets was used.

## Three archive mechanisms

* [Ramanujan's moving-center Mellin inverse](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/ramanujan_grh_moving_center_log_residual_mellin_inverse_20261211.md) recovers a hidden tail through a nonvanishing log-coordinate kernel. The current kernel is a positive Bernoulli sawtooth and its transform has zeta(2-s), not the cotangent symbol in that other problem.
* [MRB local Bernoulli spectral inversion](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/heraclitus_mrb_local_bernoulli_spectral_inversion_20261210.md) keeps Bernoulli coefficients rather than only their first moment. Here the whole Bernoulli Fourier law supplies the exact transform, including the constant 1/6.
* [Two-apex nonconstant log-periodic clock](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/kaczynski_hamilton_two_apex_upper_edge_nonconstant_log_periodic_20261211.md) warns that a growth exponent need not imply a constant prefactor. The nonzero transform here proves the converse: persistent log-scale oscillation in the weighted modulus count cannot be erased into a regularly varying variance.

The theorem applies within the independent positive sawtooth model; no general crossing-sieve logarithmic density or all-order prime-count asymptotic is asserted.
