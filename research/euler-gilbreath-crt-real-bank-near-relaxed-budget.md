# Genuine distinct-prime banks come within 2.2·10^-11 of the relaxed crossover

Let B be the [sharp fractional-slot upper budget](https://github.com/eliottcassidy2000/math/blob/0e8d121d811ff6e8ab68f9d4147d558b2ad40105/research/gilbreath-carrier-crt-sharp-reciprocal-budget.md) at length 23. The supremum over **actual finite distinct-prime banks favoring the 32-site carrier** is in

    [ B − 2.2·10^−11, B ].

This does not claim that B is attained, or that the bank attaining the true supremum exists. It uses the same first 127,945 primes, but replaces the forbidden fractional prime by finitely many distinct arbitrarily large primes.

## Separate fractional mass from the way it is spent

Write T for the budget of the full 127,945-prime prefix and P_j for its products, j=1,2,4. The signed advantage after appending one slot of mass t is

    U−Vt,  U=−1+4P_1−4P_2+P_4,  V=4P_1−8P_2+4P_4.

Its unique root is t_*=B−T. The source interval replay verifies V>0.3 and 0<t_*<6·10^−7 (see below).

Instead append mass t spread over arbitrarily large primes. The products in this limit are P_j exp(−jt). To see it constructively, start above any cutoff Z above the full prefix. Choose consecutive primes there until their reciprocal mass first passes t (which must happen by divergence of the prime reciprocal sum). The overshoot is ≤1/(Z−27); the sum of squared added weights is at most the largest added weight times the total mass. Thus as Z→∞ the appended mass tends to t and the products tend to exp(−jt). Every approximant uses distinct primes and no partial slot.

Let D(t)=−1+4P_1 exp(−t)−4P_2 exp(−2t)+P_4 exp(−4t). For t≥0, the elementary exponential remainder 0≤exp(−x)−1+x≤x²/2 gives

    |D(t)−(U−Vt)| ≤ 18 t².

If t_*≤2.2·10^−11 the prefix already gives the lower bound because U>0. Otherwise take t=t_*−2.2·10^−11. The strict bounds above give D(t)>0: the linear slack is greater than 0.3·2.2·10^−11=6.6·10^−12, while the error is below 18(6·10^−7)²=6.48·10^−12. Thus sufficiently far-out **finite** approximants actually win and have total budgets approaching T+t. The upper bound is the original fractional majorization result.

## Reuse the exact integer certificate

In the linked BigInt function primeFill, at its return branch, insert the following before returning:

```js
if(10n*deL<=3n*Nn)throw Error("need V>0.3");
if(10000000n*th>=6n*Nn)throw Error("need t*<6e-7");
```

Here deL and th are its certified lower bound for V and upper bound for t_*, with scaling Nn. These comparisons do not change the original certified fractional-slot location. The distinction from the relaxed bound is that the real bank pays a quadratic price to disperse the last mass. This concerns selected-site wheel phases, not prime attainment.
