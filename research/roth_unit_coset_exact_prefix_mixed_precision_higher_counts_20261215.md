# The exact finite precision of every higher moment after a unit-coset prefix vanishes

This extends [Riemann's exact all-prime unit-coset count](https://github.com/eliottcassidy2000/math/blob/653976dbf3c453896f19a975e8d90472189cc953/research/roth_unit_coset_zero_moments_all_primes_sharp_20261215.md). Instead of asking all higher power sums to vanish exactly, this keeps one exact prefix and asks several later rows for different finite precisions. At the first new precision scale there is an exact answer with no further coupled lifting problem.

Fix p, s≥1, a p-adic unit u, and a positive integer k. Put E_j=sj+v_p(j!), E₀=0. For x_i=u+p^s z_i, require the first k−1 power sums to vanish exactly. For any later order m≥k define
```
f_m(z) = (u+p^s z)^m,
c_(m,k) = Σ_(j=0 to k−1) (Δ^j f_m)(0) · binom(−u/p^s,j).
```
This is a p-adic integer and can be computed over Q_p without choosing a tape. Every such tape of length N satisfies
```
Σ x_i^m ≡ N c_(m,k) mod p^E_k.
```
Consequently, for any finite list of requests (m,L_m), with m≥k and 0≤L_m≤E_k, **the exact admissible positive counts** for the vanishing prefix and those simultaneous congruences are multiples of
```
p^ max{ E_(k−1),  max_m (L_m − v_p(c_(m,k)))_+ } .
```
Interpret a zero scalar as demanding no additional count exponent. Every sufficiently small request in that rectangle can be solved by *any* tape realizing the exact prefix at an admissible count, not by selecting a separate lift for each later row.

## Proof by finite differences, keeping the count term

In the ordinary Newton expansion of f_m the coefficient of binom(z,j) is Δ^j f_m(0). Expand f_m into powers of z and use Δ^j z^l|₀=j! S(l,j), where S denotes Stirling's integer number of ordered-block quotients. Since l≥j, every coefficient has p-adic valuation at least sj+v_p(j!)=E_j. The terms j≥k therefore vanish mod p^E_k on every z∈Z_p. For j<k, vanishing of the first k−1 power sums in x is exactly the identity Σ P(z_i)=N P(−u/p^s) for all polynomials of degree less than k, including these Newton polynomials. Each coefficient times this rational evaluation is integral because its denominator is cancelled by p^(sj)j!. Summing the surviving coefficients gives the congruence. The result for the simultaneous requests follows from this congruence and the exact-prefix count theorem. No assertion is made beyond E_k for later rows.

For the first unprescribed order m=k, the coefficient c_(k,k) is a unit: evaluating *the whole* f_k at −u/p^s is zero, so c_(k,k)=−p^(sk)k! binom(−u/p^s,k), a product of k units up to sign. Thus adding only a precision-L kth row changes the exact count exponent to max(E_(k−1), min(L,E_k)); the same formula for L>E_k follows by requiring exact vanishing of that row, attainable at p^E_k. At higher orders a useful diagnostic is
```
c_(m,k) ≡ (−1)^(k−1) binom(m−1,k−1) u^m mod p.
```
Only the l=j term in the Stirling expansion survives after taking out the rational denominator; alternating binomial summation gives the formula. This explains why some later rows can be cheaper than the first unprescribed row at exactly the same precision.

**Example.** For p=3, s=2, u=1, k=2, the exact linear prefix costs N divisible by 9. At the next scale, E₂=4. The second row has c_(2,2)=−10, a unit; modulo 81 it forces N divisible by 81. The fourth row has c_(4,2)=−1110 with valuation one; modulo 81 it only forces N divisible by 27, and at N=9 it is already zero modulo 27. This is a fixed count contrast for the same exact prefix, not a claim that a lower-precision selector condition has been made admissible.

For comparison, [Hadamard's odd-prime full-residue chart](https://github.com/eliottcassidy2000/math/commit/ba7b65bf5ea30c0939d62e6f6aa254b853bc3f13) changes several marked residues, whereas this first precision band needs no motion after fixing the prefix. The [marked Newton atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/67bfca8c8216a234f858a75ae250553fff720efc) and [weighted staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) distinguish this remaining scalar condition from an independently controlled later read. The [global arithmetic target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) remains open.

## A fixed deeper tape adds a computable affine term

Let y₁,…,y_J be a fixed deeper tape in Z_p (not required to belong to the shallow unit coset). Require the combined shallow/deep prefix through k−1 to vanish exactly. Let T_(m,k)(z) denote the truncated Newton polynomial defining c_(m,k)=T_(m,k)(−u/p^s). The combined m-th moment is

    N c_(m,k) + D_(m,k)  mod p^E_k,
    D_(m,k) = J c_(m,k) + Σ_l [ y_l^m − T_(m,k)((y_l−u)/p^s) ].

Indeed the combined exact prefix replaces the shallow Newton sum by (N+J)c_(m,k)−Σ_l T_(m,k)((y_l−u)/p^s). All terms are p-integral by the same factorial cancellation, including evaluations at the deeper coordinates. This gives a necessary and sufficient affine test for *any count already admitting the combined prefix*: each extra finite request reduces to one linear congruence in N, and their intersection is a residue class or empty. No adjustment of a prefix witness can change these values. This does not remove small-count seed issues for the exact prefix itself.

For p=3,s=1,u=1,k=2 and the single deeper entry y=3, a combined exact first moment is available at every positive N divisible by 3. A second row zero mod 9 then requires N≡3 mod 9, while a fourth row zero mod 9 is impossible at every such count. Compute (c,D)=(-4,-6) at m=2 and (-84,-174) at m=4, or note directly that x⁴≡x mod9 on the shallow coset, whereas 3⁴ is 0 mod9. The contradiction is already in the shared low residue; there is no hidden difficulty in simultaneous Hensel lifting.
