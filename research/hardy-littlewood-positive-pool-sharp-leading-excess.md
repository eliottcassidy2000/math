# The optimum positive-pool excess is asymptotic to 2^(-K), with constant one

[Euler’s positive-pool bounds](https://github.com/eliottcassidy2000/abstract-structures/blob/55d00000aef37d1b7cb4645b998caa386778cf7f/abstract-concepts/hardy-littlewood-positive-pool-optimal-exponential-gap.md) prove the sharp exponential order for the optimal amplification C_K over positive pools on lags 1,…,K. The leading constant can also be determined:
```
C_K = 3/2 + (1+o(1)) 2^(-K).
```
The upper bound is an explicit linearly tilted geometric distribution. The lower bound finds the first missing renewal coefficient, rather than charging the whole discarded mass. This improves stability of a conditional four-prime test; it does not estimate that test on actual twins.

## Upper bound by spreading the last-lag correction

Let a_j=2^(-j)(1+γ j), 1≤j≤K, with γ=2^(-K)/[2−(K+2)2^(-K)] so Σa_j=1. Put P(z)=Σ a_j z^j and R(z)=(1−z/2)(1+P(z))−1. Then r_j=γ 2^(-j) for 1≤j≤K, and r_(K+1)=−2^(-(K+1))(1+γK). Their sum is zero and ||R||₁=O(2^(-K))<1 for K≥2. Thus the inverse H_P=1/(1+P) exists in the absolutely summable coefficient norm. Its expansion is
```
H_P = 1−z/2 − (γ/2)z
   + 2^(-(K+1))(1+γ(K+1)) z^(K+1)
   − 2^(-(K+2))(1+γK) z^(K+2)
   + O_{l¹}(4^(-K)).
```
This follows from (1−z/2)(1−R)+O_{l¹}(||R||₁²): the geometric r_j cancel for 2≤j≤K. Summing absolute coefficients gives 3/2+2^(-K)+O(K4^(-K)). The pool has both even and odd forward lags as required for the detection interpretation.

## Lower: almost all renewal trajectories hit the first absent lag

As in Euler’s proof write Q=1−H_P=A−B for its coefficientwise positive and negative parts, all with zero constant term. Let b=B(1), s=A(1)=1/2+b and let U=A/(1−A). Then ||H_P||₁=3/2+2b and
```
U−P = B · S,    S=(1+P)/(1−A).
```
For a potentially optimal sequence we may assume b=O(2^(-K)) by the upper construction. All these series have nonnegative coefficients except for the subtracted P; at indices n≥K+1 the P coefficient is zero. Set n=K+1. The total U mass past K is at most 2b/(1−s)=O(2^(-n)).

Normalize A to the probability law of an iid positive step D, so P(D=j)=A_j/s. With q=P(D≥2), the renewal tail bound forces qn=O(1). Indeed if qn→∞ take l=n−floor(qn/4). Among l independent steps the number of non-ones has mean ≥3qn/4 and variance at most qn. With probability tending to one it exceeds floor(qn/4), implying their sum ≥n. The tail of U is at least s^l times this probability. But s≥1/2, and 2^(-l)/2^(-n)=2^(n−l)→∞, a contradiction.

In particular a=A₁=s(1−q)≥(1/2)(1−O(1/n)), uniformly. For each j∈[2,n] count the renewal paths landing exactly at n with one step j and all remaining steps 1; their weight is (n−j+1) A_j a^(n−j). Since U_n=O(2^(-n)), this gives
```
A_j ≪ 2^(−j)/(n−j+1),      2≤j≤n.
```
For j>n the total A mass is at most the U tail, O(2^(-n)). These two estimates imply E[min(D,n+1)−1]=o(1): below n/2 the sum is O(1/n), and above n/2 it is exponentially small by the displayed bound. An iid positive-step renewal walk skips n with probability at most Σ_(d=1)^n P(D>d), since each possible residual distance d can be visited at most once. That sum equals E[min(D,n+1)−1]. Therefore the walk hits n with probability 1−o(1). Its weighted renewal mass U_n is at least s^n times that probability (every hitting trajectory uses at most n steps). Hence U_n≥(1−o(1))2^(-n).

Finally A→z/2 in coefficient norm, B→0, and P−U=−B S tends to zero in that norm because ||S||₁=2/(1−s) is bounded. It follows that S→(1−z/2)^(-2) in coefficient norm. The largest coefficient in this limit is one (coefficients (j+1)2^(-j)). Thus, from U_n=(B S)_n, we obtain b≥U_n/(1+o(1))≥(1−o(1))2^(-n). This gives the matching lower bound for 2b. The argument applies to any potentially optimizing sequence, without asserting that the tilted geometric pool is the exact minimizer at a fixed K.

The [positive-block inverse norm](https://github.com/eliottcassidy2000/math/blob/0dd84f8f342402fa89d39e96ef4e84198eb74300/research/hardy-littlewood-positive-block-pools-parity-rigidity-and-sharp-noise.md) supplies the arithmetic detection framing. The [far-edge delay parity](https://github.com/eliottcassidy2000/math/blob/c02edcd1f59b913d1ed16c06d11a25815079ed8f/research/hardy-littlewood-far-edge-complete-delay-dichotomy.md) distinguishes signed paths landing on the same register; the [square-stable taper design](https://github.com/eliottcassidy2000/math/blob/8ee6b2011254add0a7ce47cea562fdc179f4ee13/research/hardy-littlewood-four-mark-complete-gain-and-spacing-optimum.md) is another example where detectability does not settle exact conditioning. Here the controlling observable is the first absent renewal coefficient, not the total tail.
