# Weighted row deletion in the folded two-mark twin pool

Use the actual-prime measure and the four switch sectors of the [folded address deletion theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/13c778ad19bb8bca47e4313ced4004a7390a7b8e/abstract-concepts/hardy-littlewood-folded-address-sparse-graph-deletion.md). An arbitrary moving set E of folded address pairs need not have uniformly few partners. Let K_a be its row degree, L=log X, and G(a)=∏_(p|a,p≥5)(1−4/p)^−1. Set A(a)=log(a)G(a) for unswitched prime rows and A(a)=G(a) for switched integer rows. Then, in each sector,
```
μ_X(E) ≪ L^(-2) Σ_a (A(a)/a) log(1+K_a) + X^(-1/8)L³ .
```
Thus a weighted mean log row degree o(L) makes the deleted mass negligible, even with unrestricted rows. The measure is actual twin-prime carry weight, not uniform weight over integer addresses.

## Proof

The row marginal is O(A(a)/(aL)). Sieve the original two primes in its marked progression, adding the quotient prime as a third form if switched. The log weight of that quotient pays for the extra sieve logarithm. The untouched coordinate has total log-divisor weight ≤L+O(1) at every start. Consequently rows with K_a>X^(1/8) can be charged to the stated sum by using log(1+K_a)≥L/8. The same marginal shows any single unrestricted row costs O(1/L), since A(a)/a is bounded uniformly.

Among the remaining rows, pairs with ab>X^(3/4) cost O(X^(-1/8)L³) by the literal CRT count from the original theorem, using max K_a≤X^(1/8). For the rest, the joint upper sieve gives per-pair weight O(A(a)B(b)/(abL²)), with B the analogous factor on the second coordinate. Its harmonic prefix is O(log(2Y)), by prime harmonic summation when unswitched and the convergent divisor expansion of G when switched. Also B(b)/b≪b^(-1/2). For a nonempty row split at Y=(1+K_a)². The prefix costs O(log(1+K_a)); its selected tail has at most K_a terms of size O(Y^(-1/2)), and hence costs O(1). Empty rows cost zero. Summing proves the bound.

The weighted harmonic total of all rows is O(L), so this strengthens the maximum-degree hypothesis; in particular one may select all partners on any collection of rows of harmonic weight o(L). It gives no lower bound for the prime main term on the surviving addresses.
