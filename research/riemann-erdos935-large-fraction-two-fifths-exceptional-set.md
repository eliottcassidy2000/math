# Erdős #935(iii): a 2/5-power exceptional set without abc

For any fixed block length k≥2 and fixed c>0, the number of starts X≤n≤2X with
```
  Q_2(n(n+1)…(n+k−1)) ≥ c · n(n+1)…(n+k−1)
```
is O_(k,c,epsilon)(X^(2/5+epsilon)), for any epsilon>0. In particular this improves the elementary O(sqrt X) bound for large-fraction exceptions in [#935(iii)](https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/935.lean), but does not exclude an infinite sparse sequence. The estimate includes k=2, where no pointwise vanishing is expected.

## Discard the large odd cores

The [exact comparison of #367 and #935](https://github.com/eliottcassidy2000/math/blob/8b6a089a71e601e1dfa2e5d86c1771d8a0d81205/research/erdos-367-935-sharp-marked-block-conversion.md) or just a bounded small-prime comparison shows that the product of the individual powerful fractions is ≥c/C_k. Each individual fraction is at most one. Hence for the first two sites we have
```
   n = s_0 b_0³ x²,     n+1 = s_1 b_1³ y²,
```
where s_i are positive integers bounded in terms of c,k, and b_i are squarefree, the odd valuation cores of the powerful parts. If either b_i>B, count that site alone: for each fixed s_i and b_i the number of square parameters is ≤sqrt((2X+1)/(s_i b_i³)). Summing over b_i>B gives O_(k,c)(sqrt(X/B)) starts. No +1 is needed when counting possible positive square parameters by their upper bound.

## Uniform count in a fixed coefficient pair

Fix the two bounded s_i and b_i≤B and put A=s_0 b_0³, D=s_1 b_1³. Subtract the equations to get
```
   (A x)² − (AD)y² = −A.
```
If AD is a square, use the integer factorization into the two conjugate linear factors, giving at most O(tau(A)) positive pairs up to absolute constants. Otherwise write AD=D_0 e² with D_0 squarefree. The element alpha=A x+e y sqrt(D_0) is an algebraic integer in the real quadratic field and has norm −A. Its principal ideal is an integral ideal of norm A. There are at most tau(A) such ideals: at each rational prime power p^j in A there are at most j+1 choices by the three quadratic splitting types. For each ideal, two generators differ by a unit. Here alpha is positive and lies between 1 and 2 sqrt(A(2X+1)); multiplying by a positive real quadratic unit >1 changes it by a factor bounded universally away from 1. For example its norm is ±1 and its integer trace forces it to be at least the golden ratio. Thus each ideal accounts for O(log(2XA)) solutions in the range, with an absolute constant and no dependence on the real quadratic discriminant. The map from solutions to alpha is injective.

There are O_(k,c)(B²) coefficient pairs. With B=X^(1/5) their total count is O_(k,c,epsilon)(B² X^epsilon), absorbing the divisor bound and logarithm into epsilon. The discarded part is O(X^(2/5)) as well. This proves the stated estimate.

This complements [Littlewood's bounded-support cutoff](https://github.com/eliottcassidy2000/math/blob/1e9e2a70c00b06fcebb25e417444c84377d38b48/research/littlewood-erdos-367-935-bounded-cubic-support.md): two sites suffice to count, while three sites can prove finiteness for fixed cores. We avoid a nonuniform integral-point height cutoff by counting norm orbits in a dyadic interval. The result concerns large fractions of the whole block, unlike the much lower cutoff in [the 2/3 estimate](./riemann-erdos367-935-unconditional-two-thirds-exceptional-set.md).


## Refinement: no logarithm or epsilon loss

[The parallel Pell calculation](https://github.com/eliottcassidy2000/each-problem/blob/58d339d0a51e7896a5e3b5f052f7dc7159f14107/erdos-935/powerful-block-sharp-comparison-and-thin-exceptions.md) gives a simpler improvement when kept on a dyadic interval. For fixed A,D and solutions D y_i²−A x_i²=1, set u_i=√(n_i+1)+√n_i=√D y_i+√A x_i. The inverse is √D y_i−√A x_i. Thus u_2/u_1 and its inverse sum to twice the integer D y_1 y_2−A x_1 x_2. For distinct solutions ordered with u_2>u_1, that sum is at least 4, and u_2/u_1≥2+√3. But throughout [X,2X] the ratio of the largest possible u_i to the smallest is at most √2, so **there is at most one start per ordered coefficient pair in a dyadic interval**. No ideal count or unit estimate is needed. Therefore the small-core contribution is O(B²); B=X^(1/5) gives O(X^(2/5)) without epsilon or logarithms. Summing dyadic intervals also gives O(X^(2/5)) for all starts up to X.
