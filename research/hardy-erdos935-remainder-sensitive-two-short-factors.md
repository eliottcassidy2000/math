# Retaining the two short-factor menus improves the threshold-12 count unevenly

[Euler's two-short-factor determinant](https://github.com/eliottcassidy2000/math/blob/e82f7454e76616ba800c8a6fbdd8d893d8293f36/research/erdos935-two-short-factors-determinant-gap.md) gives an O(X^(1/50)) bound for the four threshold-12 placements. The two placements with the remainder-5 site immediately below W⁴ satisfy the stronger **O(X^(1/58))** bound. The other two still give O(X^(1/50)) by this argument. Both statements tolerate a fixed bounded discarded factor at W⁴−1, with an exact fourth-power anchor.

## Two short factors with possibly different menus

Fix k≥3 and a finite exceptional prime set. Outside that set suppose W−1 and W+1 each admit exponent multiples of k, or exponents ≥k in prescribed nonzero remainder menus with least elements s_- and s_+ respectively. The number of W≤Y is

```
O(Y^((s_-+s_+)/(s_-s_+ + k(s_-+s_+)))).
```

For either side write the factor canonically as b a^k. At exceptional primes leave just the exponent mod k in b, which gives a bounded choice. Elsewhere a nonzero remainder s contributes exponent exactly k+s to b. Write b's nonexceptional part as the product of squarefree bases raised to these exponents. With σ the least allowed remainder, there are O(T^(1/(k+σ))) such coefficients ≤T: sum the count of the smallest-exponent base over all other bases, using the convergent sums of their powers with exponents (k+s)/(k+σ)>1. The corresponding b^(−1/k) tail is O(T^(−σ/[k(k+σ)])) by dyadic summation.

On Z≤W<2Z, impose separate bounds T_- and T_+. Small-small contributes at most O(T_-^(1/(k+s_-)) T_+^(1/(k+s_+))) by Euler's fixed ordered coefficient-pair uniqueness. The bad tails contribute O(Z^(1/k)(T_-^(−s_-/[k(k+s_-)])+T_+^(−s_+/[k(k+s_+)]))). Choose T_±=Z^(τ k(k+s_±)/s_±) so both tails cost Z^(1/k−τ). Balancing against small-small gives τ=1/[k(1+k(1/s_-+1/s_+))]. This proves the exponent; dyadic summation preserves it. For equal minima s, it simplifies to 2/(2k+s).

## Threshold 12

If W⁴−1 has singleton menu {s}, the valuation of every odd prime in W−1 or W+1 equals its valuation in W⁴−1. Remove the finitely many possible discarded primes into the exceptional set; each short factor then inherits the same menu. Set k=12, s=1 or 5, and Y=O(X^(1/4)). This gives respectively 1/50 and 1/58. The local placement restriction for unit discard is [Littlewood's exact order table](https://github.com/eliottcassidy2000/math/blob/4a92ba6462e52674d1d62c93277cb36c1c00f508/research/littlewood-erdos935-threshold12-local-signed-order.md); in the bounded-discard statement use the specified anchor and predecessor and do not assume that unit-discard parity exclusions persist. This counts candidate starts in two named strata, not the full Erdős problem.
