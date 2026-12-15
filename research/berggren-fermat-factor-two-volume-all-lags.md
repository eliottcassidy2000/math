# Sharp two-volume lag precision at every odd Fermat factor

The [Fermat-factor volume clock](https://github.com/eliottcassidy2000/math/blob/2652b3e99f40300a4a754eddd3b64e485cccf839/research/berggren-fermat-factor-volume-dyadic-clock-and-next-digit.md) gives a sharp consecutive-rung test. The [ternary lag law](https://github.com/eliottcassidy2000/math/blob/68cb36008f5da465a5d8ae81af1cb926384e2963/research/berggren-two-rung-volume-ternary-sharp-lag.md) handles p=3. The other odd factors have the following uniform rule, including p=5.

Let p≥5 divide F_k, e=v_p(F_k), let t be the first parameter in the stable Smith regime, and use W(t)=4t(t+1)((t−1)/p^e)^2, a unit. Put r=2^ℓ for a positive lag ℓ, and a=v_p(r−1). Given exact W(t), the least normalized precision of W(t^r) distinguishing the two surviving phase balls is
```
p^(e+a+1)       for p≥7,
5^(e+a+2)       for p=5.
```
Equivalently, set c=v_p(5) and u=(t−1)/p^e. The first residual digit is
```
[W(t^r)−r²W(t)]/p^(e+a+c) ≡ W(t)·r²·(5/p^c)·((r−1)/p^a)·u/2 (mod p).
```
It has opposite nonzero values on the two phase lifts. At one digit less the second read is merely r² times the first and cannot distinguish them. LTE gives a=0 unless 2^(k+1) divides ℓ; on those resonant lags a=e+v_p(ℓ). In particular at 641 the consecutive-rung repair needs the second digit, whereas lag 64 needs the third. It works for a prime factor regardless of whether the Fermat number is prime.

**Proof.** For x=t−1, the exact factorization of the ratio is
```
R_r(t)= t^(r−1)·(t^r+1)/(t+1)·((t^r−1)/(t−1))² .
```
Expand through quadratic order:
```
R_r(t) ≡ r² + (5/2)r²(r−1)x + (5/6)r²(r−1)(4r−5)x²
          mod p^(a+3e).
```
For the first factor, v_p(binom(r−1,j))≥a−v_p(j) controls the tail. For the second, use t^r−t=t(t^(r−1)−1) and the unit denominator t+1. For the last inner factor use v_p(binom(r,j))≥a−v_p(j(j−1)) for j≥4. Since p≥5 and v_p(x)=e, all discarded terms have valuation at least a+3e. Multiplying the three quadratics gives the displayed coefficient; importantly it, too, carries a factor of five. The linear term therefore controls the first active digit even at p=5, in contrast with the quadratic contribution on some ternary lags. As r is prime to p, the coefficient at the first active digit is nonzero. The two phases sharing exact W have opposite u mod p (the proof of the first-volume clock), giving the lower and upper bounds on precision. LTE applies because v_p(2^(2^(k+1))−1)=e and ord_p(2)=2^(k+1).

A finite check used 936 unit-and-lag fixtures, including p=5,17,257,641 and higher-depth synthetic regular charts at p=7 and 101. This reconstructs a local clock phase; it does not construct a global arithmetic lift.
