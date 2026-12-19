# Transfer the powerful-block tail to polynomial thresholds

Fix block length k and 0<delta<1/(k+1). For either observable F(n)=Q_2(∏(n+i)) or F(n)=∏Q_2(n+i), let F_* be its same-local-address model: sample x in the profinite integers with Haar measure and use all k shifts x+i. Then uniformly for thresholds Y≤X^delta,
```
  # {X≤n≤2X : F(n)>Y}
      = X · P(F_*>Y) + O_(k,delta)(X^(1−delta/2−c))
```
for some c=c(k,delta)>0. Integer endpoint rounding adds O(1). In particular the [local tail law](https://github.com/eliottcassidy2000/math/blob/e8d8b9e37c578179e301e42943b838460061c0b9/research/erdos-367-935-local-powerful-block-tail-law.md) transfers with a relative o(1) error for Y→∞ in this polynomial range, beyond the earlier logarithmic transfer. This is far below the all-start conjecture test at n^(2+epsilon).

## Retain the entire named vector of powerful parts

Let q_i=Q_2(n+i) and B=∏q_i. The other statistic is B times a bounded periodic factor from p<k, by the [exact ratio formula](https://github.com/eliottcassidy2000/math/blob/8b6a089a71e601e1dfa2e5d86c1771d8a0d81205/research/erdos-367-935-sharp-marked-block-conversion.md): it only depends on n modulo ∏_(p<k)p². Separate these finitely many phases if needed. Drop all starts with B>L=X^lambda. The [powerful subproduct count](./riemann-erdos367-935-unconditional-two-thirds-exceptional-set.md) with a general cutoff L bounds the loss by X^{o(1)}(X/sqrt L+L+sqrt X): a single assigned factor exceeds a constant times L, or a minimal subproduct lies between a constant times L and L². In the local model the same loss is L^(−1/2+o(1)) by its tail law. Alternatively its moment of order 1/2−epsilon is finite by the Euler product, which is enough here.

For each powerful vector q with ∏q_i≤L, Q_2(n+i)=q_i iff q_i|n+i and the quotient (n+i)/q_i is squarefree and coprime to q_i. There are at most L^(1/2+o(1)) such vectors: their product is powerful and can be factored into k named factors in at most d_k(product)=product^o(1) ways. Note that we do not assume the q_i themselves coprime in this enumeration.

## Squarefree sieve and CRT comparison

Use the Möbius identity for squarefreeness, keeping square divisors indexed by r≤Z. For each term thus obtained, and after using the divisor sum for coprimality to q_i, all conditions are one CRT class or none: for each i the combined local divisibility is q_i*lcm(r_i²,ℓ_i)|(n+i), where ℓ_i divides rad(q_i). A previously selected finite phase is just one extra congruence. Counting in [X,2X] differs from X times the corresponding Haar measure by O(1) per term. The total comparison error is L^(1/2+o(1)) Z^k.

The actual truncation error is X^{1+o(1)}/Z+X^{1/2+o(1)}. Indeed it is supported on starts for which some r>Z has r²|n+i, whose number is O_k(X/Z+√X). At each such start the number of compatible q choices and the total absolute weights of the squarefree truncations are bounded by a fixed power of the divisor function of the shifted integers, hence X^o(1).

For the Haar model, let D_i be the total number of square divisors of the profinite x+i, indexed by their positive square roots. All fixed moments of D_i are finite: the level floor(v_p(x+i)/2) has a geometric tail with ratio p⁻², so the moment of its count plus one is 1+O_s(p⁻²), and across p the factors are independent. Products of the D_i also have all fixed moments, by Hölder, without independence of the shifts. For a fixed q-vector the two indicators before/after truncation cannot differ unless a shifted input has a square divisor root greater than Z. This event has probability O_k(1/Z), by summing 1/r². On it, the absolute difference (including the unexpanded coprimality indicator) is bounded by 1+∏D_i, as each square divisor of a quotient also divides the original shift. Hölder thus bounds the expected difference by O_(k,epsilon)(Z^(−1+epsilon)) per vector for any epsilon>0. Total Haar truncation cost, after multiplying by X, is at most X L^(1/2+o(1)) Z^(−1+epsilon).

Finally choose L=Z=X^lambda with delta<lambda<1/(k+1), close enough to delta if necessary. Then L^(1/2)Z^k has exponent (k+1/2)lambda<1−lambda/2, the model truncation has exponent 1−lambda/2+small loss, and the other terms are no larger up to small losses (lambda<1/(k+1)≤1/2). All are below 1−delta/2 by a fixed positive amount. The full local tail is of order Y^(−1/2)(log Y)^(k−1), so the error is small relatively when Y tends to infinity. The proof uses finite-window CRT and the local model only; it does not assume independent values at neighboring actual starts or resolve the pointwise abc-dependent bound.


## Improvement: a product cutoff reaches delta < 2/5 for every fixed k

Replace the k separate caps r_i≤Z by a single product cap ∏r_i≤Z in the expanded Möbius sum. The number of these ordered tuples is Z^(1+o(1)), so the CRT remainder is now L^(1/2+o(1))Z^(1+o(1)). For a fixed q-vector, the truncation error is supported where there exists a square-divisor root tuple for the original shifted inputs with ∏r_i>Z. The actual pointwise weight is still X^o(1) after summing the q-vectors, and the Haar weight per vector is still bounded by 1+∏D_i.

For actual starts, if a single r_i>Z, the preceding single-root bound applies. Otherwise choose the shortest subproduct R> Z of the roots, in [Z,Z²]. The CRT modulus for those squared roots is at least R²/C_k: any overlap is bounded by the differences of the fixed offsets, because gcd(r_i,r_j)^2 divides i−j for a compatible tuple. Thus count O_k(X/R²+1) per ordered tuple, and there are at most d_k(R)=R^o(1) tuples of product R, with finitely many choices of offset subset. The total actual truncation error is therefore
```
    X^o(1) (X/Z + sqrt X + Z²).
```
For Haar x, use U=∏_i max{r:r²|x+i}. Its moment of any order s<1 is finite. At p≥k only one shifted input can be divisible by p, so the local moment factor is 1+O_(s,k)(p^(s−2)). At p<k at most one valuation is unbounded: all the others are controlled by the fixed offset differences, so each of these finitely many factors is finite by the geometric valuation tail. The event U>Z has probability O_(k,epsilon)(Z^(−1+epsilon)); Hölder with the same square-divisor moments absorbs its weight. Thus the Haar count error remains X L^(1/2+o(1)) Z^(−1+epsilon).

Take L=Z=X^lambda for delta<lambda<2/5. All errors above are X^(1−lambda/2+o(1)) or smaller, since 2lambda<1−lambda/2. This proves the stated comparison uniformly for any **delta<2/5**, independent of the fixed block length. The earlier independent-box cutoff remains valid but is not needed for this range.
