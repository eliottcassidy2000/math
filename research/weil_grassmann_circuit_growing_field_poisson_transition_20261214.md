# Growing-field precision reversals have a Poisson window

The [fixed-q entropy transition](https://github.com/eliottcassidy2000/math/blob/a577bc9a8478af96f24634b864c01d206c2c83f1/research/grassmann_circuit_entropy_transition_odd_field_precision_reversals_20261214.md) is not uniform in field size. Let the finite field size q grow with circuit length m and write γ=m/q. Suppose
```
γ = (log m)/2 + (log log m)/4 + C + o(1)
```
for a fixed real C. The critical constant is **C*=log 2+(log π)/4**. If C<C*, there are no interior negative reads for sufficiently large m: the exceptional first nonzero read is followed by positive reads. If C>C*, put w=2 sqrt(C−C*). The interior negative reads occur on the even lattice at distance approximately γ from the last layer: their number is
```
w sqrt(γ) + o(sqrt(γ)).
```
More precisely, for distance r=m−k from the reversed coefficient index k, all even r with |r−γ|/sqrt(γ)≤w−ε are negative, and all even r with |r−γ|/sqrt(γ)≥w+ε are positive, for every fixed ε>0. Odd r in the interior are positive. Consequently the number of reversals is 2w sqrt(γ)+o(sqrt(γ)) above the critical constant, not a positive fraction of m in this scaling. This is a finite framed Grassmann comparison, not an absolute shtuka.

## Keep the exact near-end coefficient instead of a fixed-field entropy estimate

In the signed norm formula of the source, put k=a−1 for the read modulo p^(fa), where q=p^f, and t=q−1, H=q^(m−1). For 2≤k≤m−2, after division by H/t the two terms are an alternating coefficient P and a positive correction
```
D_k=t^(m−1)(1−1/H)[t(k−1)−1].
```
Here the sign in front of P is (−1)^(m+k−1)=(−1)^(r+1), with r=m−k. The main part of P has the exact positive expansion
```
binom(m,k) q^k · E[ r(r−1) / ((r+Y)(r+Y−1)) ],
Y ~ Binomial(k,1/q).
```
This is the source's coefficient ratio with the binomial variable replaced by its complement. The other pieces are the coefficient of (z/H)(1+qz)^m/(1+z)² and the subtraction (1+qz)(1+z)^(m−2). For k≥m/2 both are negligible relative to the displayed term, uniformly: its expectation is at least 2/[m(m−1)], the added coefficient is bounded by H^−1 binom(m,k−1)q^(k−1), and the subtracted coefficient is at most (q+1)binom(m,k). In particular P is positive there. For 2≤k<m/2, the absolute ratio |P|/D_k is negligible: bounded by a universal constant times (q/(q−1))^m binom(m,r)q^(−r), with r≥m/2. Using binom(m,r)q^(−r)≤γ^r/r! proves the claim even though the main coefficient need not be approximated at the far endpoint.

## The Poisson local profile, and no other window

For bounded u=(r−γ)/sqrt(γ) we have Y/γ→1 uniformly in probability (its variance is O(γ)) and r/γ→1. Thus the expectation in the displayed main coefficient tends to 1/4. Also (q/(q−1))^m∼e^γ, binom(m,r)q^(−r)∼γ^r/r!, and D_k∼m(q−1)^m. Stirling, uniformly on bounded u, gives the ratio
```
P/D_k = [exp(2γ)/(4m sqrt(2πγ))] exp(−u²/2) (1+o(1))
      → exp(2(C−C*)−u²/2).
```
The coefficient changes sign only when r is even and this ratio exceeds one.

For localization, the expectation is at most one, so for k≥m/2 there is an upper bound of the form O(e^γ γ^r/(m r!)), uniform in this region. The sequence γ^r/r! is unimodal by its consecutive ratios. At the two edges r=γ±K sqrt(γ) it is asymptotic to e^γ exp(−K²/2)/sqrt(2πγ), and is no larger farther out. For fixed C a sufficiently large constant K makes this upper bound <1, so no distant negative reads are missed. Within that bounded window the limit profile above controls all closed subintervals separated from its two threshold points. Counting every other integer gives the stated asymptotic, because the unresolved boundary strips have arbitrarily small normalized width. At C=C* the same argument only bounds the number of interior negatives by o(sqrt(γ)); no definitive rounding law is claimed there.

The first precision is tied, the exceptional next one negative, and the last reversed coefficient and later plateau are positive as in the exact source formula; the proof of these endpoint signs is algebraic in q,m. Between field-sized samples the log-image difference interpolates linearly, so sampling at every prime-power precision does not create additional reversals. This is the near-end counterpart of the [graded Smith comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9978f02717e4dc04b9d951d210ef6ff56fe33748/abstract-concepts/grassmann-binary-circuit-sharp-smith-alternation.md): the fixed-field transition uses a bulk binomial entropy, but a growing field confines the competition to a Poisson-scale band near the final layers.
