# Marked square-sum lifts at arbitrary good moduli, within a subpower of quartic height

Fix an odd positive squarefree center C and a fixed core D₀ as in the [worst-case conic construction](https://github.com/eliottcassidy2000/math/blob/d041c50187f9724d2b76026fed5964f69ceeb0c9/research/square_sum_marked_lift_prime_power_worst_case_quartic_conic_20261214.md). Put N=D₀Q, where Q is coprime to the core and the fixed bad-prime set, with **no restriction on the number of good prime factors or their exponents**. For every ε>0, every admissible fully marked conflict has a positive distinct lift with maximum root/witness coordinate O_(C,D₀,ε)(N^(4+ε)). Height here means the conflict coordinates, as in the linked construction; the corresponding positive integer port labels are their squares minus C.

More exactly put
```
w=ω(Q),  H=∏_(ℓ|Q)(1−χ_ℓ(2C)/ℓ),  L=∏_(ℓ|Q)(1−ℓ^(−1/2))^(−1),
B = K max(1, 2^w L/[H (log(2Q))^(2/3)]).
```
For a sufficiently large fixed K depending on the core and charts, the lift has root height O_(C,D₀)(N⁴ B²). This recovers the bounded-width quartic result in its range and extends it to arbitrary products of good primes with an explicit overhead. It is a worst-case same-mark statement, not an optimal exponent claim.

## Enlarge the smooth first-column window while keeping the same conic

Fix the seed T₀, the mod-N mark T, and the seed first-column class modulo D₀ as in the linked proof. The first columns mod Q satisfy det(x,Tx)=v₀, with smooth conic point count QH, and the second column is uniquely determined mod Q. The CRT of the [Weil/Salié bound as used in that construction](https://github.com/eliottcassidy2000/math/blob/d041c50187f9724d2b76026fed5964f69ceeb0c9/research/square_sum_marked_lift_prime_power_worst_case_quartic_conic_20261214.md) bounds the nonzero conic frequencies by
```
2^w √Q · √gcd(Q,m₁,m₂).
```
Expand the search box in the *same open cone* by taking the two fixed smooth weights at scale NB rather than N. A prime p outside D₀Q that divides both candidate coordinates imposes a new progression of step D₀p. After periodization mod Q the coordinate coefficients obey
```
|Ŵ(m)| ≪_A (B/p)(1+B|m|/p)^(−A).
```
The zero coefficient is exactly (B/p) times the respective weight integral by periodization, independently of progression offset. In least absolute representatives the nonzero absolute sum on frequencies divisible by h is O(1/h), by integration of the decreasing majorant on this mesh. Hence the two-coordinate absolute sum on nonzero vectors divisible by h in both entries is O(h^(−2)+B/(ph)). Bounding the square root of the gcd by the sum over its divisors of √h gives an error for the p-weighted conic count of
```
O(2^w √Q [1+(B/p)L]).
```
Here the first divisor sum is bounded by ζ(3/2), and the second by L: finite geometric sums at each prime are at most (1−ℓ^(−1/2))^(−1). The argument with p=1 supplies the total weight. Each count for a prime p has main term exactly the total main term divided by p², because the progressions act by affine units mod Q.

## Optimize the small–large split at the dilated scale

Use R=√Q B(log(2Q))^(1/3). The total main-term weight of nonprimitive columns from p≤R costs a fixed fraction <1 of the total (sum 1/p²). Summing the errors by the elementary prime-counting upper bound gives
```
O(2^w √Q [R/log(2R)+ B L log(2R)]).
```
This includes sufficient room for the unconditioned error at p=1. Divide by QHB². Since log R is comparable to log Q and B≪Q^o(1), the first term is O(2^w/[HB(log Q)^(2/3)]), and the second O(2^w L log Q/[H√Q B]). The first is O(1/K); the second tends to zero with K fixed.

For p>R, write x=p x′. The possible x′ lie in a box of size O_(D₀)(QB/R), giving O_(D₀)((QB/R)²) nonzero pairs for large Q. Each pair fixes a unit value of p² mod Q, leaving at most 2^w residues for p. Since p≪_(D₀)QB, each residue contributes O_(D₀)(B) possible integers p (no prime distribution input needed). Thus the large-prime charge is
```
O_(D₀)(2^w B (QB/R)²).
```
Relative to QHB² this is again O_(D₀)(2^w/[HB(log Q)^(2/3)])=O_(D₀)(1/K). Primes dividing Q do not divide both coordinates by the unit conic right side, and primes dividing the fixed core are excluded by its primitive column. Choosing K large leaves positive weight on primitive columns in the scaled cone.

The estimates B≪Q^o(1) used here follow uniformly because 2^ω(Q)=Q^o(1) (the product of w different primes is at least w!), and L and H^(-1) are at most exp(O(w)). More precisely L and H^(-1) are exp(o(w)) as w grows uniformly across good moduli: the contribution of sufficiently large primes per factor is arbitrarily small and the remaining finite primes have bounded product.

## Retain the mark during completion

The primitive column has size O(NB) and the same mod-N class required by the conic. Complete it by Bézout to a determinant-one integral matrix with all entries O(NB). The second-column correction remains one shear modulo N, not modulo NB; choose a positive representative t=O(N) beyond a fixed lower threshold. The cone and positivity argument in the inherited proof is unchanged by scaling the first-column size. The completed conjugator has entries O(N²B), and its conjugate of the chosen bounded seed has entries O(N⁴B²). Thus the modular width is paid once in the search box and once in the shear, without adding any growing arithmetic restriction on the precision factors.
