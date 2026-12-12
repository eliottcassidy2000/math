# A one-shell rank pulse cannot also hide the tournament count

The [rank-only carry construction](./euler_27_carry_delays_first_mixed_smith_probe_20261212.md) isolates exactly one p-adic shell. In a separate one-prime block, that economy is impossible if the unpowered invariant-tournament count must also be invisible. The obstruction is an exact summation-by-parts identity. It also gives the full delayed return profile of [Gauss's joint construction](https://github.com/eliottcassidy2000/math/commit/ebe80ab3dc15d823571a5c3dd2eef2b85714892d).

## Exact sign-change theorem

Take two inventories U,V of cycles of lengths 1,p,p²,…, for p odd. Assume they have equal state mass and equal number of cycles. Let c_i be the U-minus-V multiplicity at p^i and n_i the sum of those multiplicities. Let W(i)=Σ_j c_j p^min(i,j), the difference in powered cycle counts/nullities. Then W(0)=0 and W is eventually zero. Write G for the ordered gcd quadratic form on a cycle inventory. The exact identity is
```
                  G(U)−G(V) = Σ_(i≥1) W(i) n_i.
```
Indeed G has the tail representation t_0²+(p−1)Σ_(i≥1)p^(i−1)t_i². The product of the two tails' difference and sum gives (W(i)−W(i−1)) S_i, where S_i is the sum of tails of U and V. Discrete summation by parts replaces S_i by S_i−S_(i+1)=n_i. Thus the signed rank waveform and the physical mass at its marked levels are paired, not independent.

If W is nonzero and everywhere nonnegative, the right side is strictly positive. At the first index i attaining its positive maximum, W(i)>W(i−1) and W(i)≥W(i+1). Subtracting the two successive weighted differences shows c_i>0, hence n_i>0 there. Negating gives the analogous statement for nonpositive W. Since the invariant-tournament exponent is (G−C_0)/2, equal unpowered tournament counts force every nonzero W to take **both signs**. In particular a one-shell pulse cannot be repaired by adding common cycles, even at arbitrarily large lengths: such padding only increases n_i.

## Exact all-depth signed boxes in the parity product

The local [Gauss block](https://github.com/eliottcassidy2000/math/commit/ebe80ab3dc15d823571a5c3dd2eef2b85714892d) with difference (X−1)²(X−p) realizes exactly two nonzero shells, hence the support minimum just proved. At base precision i=1 it has W=p(p−1) and ΔG=p²(p−1). At i=2 it has W=−p²(p−1) and
```
                 ΔG = −p³(p−1)(2p²+4p+1).
```
For the last identity, after powering by p² the V side consists entirely of fixed sites. The U side has p² cycles of length p and the rest fixed, on the same N=p(p+1)(3p+1)/2 sites. Its ordered gcd sum differs from N² by (p−1)p²(−2N+p³), giving the claim. For i=0 both differences vanish, and for i≥3 every state is fixed and both vanish again.

Shift the entire local inventory by multiplying each length by p^a. At precision i=a+j with j≥0 the cycle contrast scales by p^a and the quadratic contrast by p^(2a). For i<a both contrasts stay zero, also by the scaling of all powered lengths and multiplicities. In particular ΔG/W has the same sign in both shells and its magnitude is p^(a+1) or p^(a+1)(2p²+4p+1).

In the parity product across any disjoint list of primes, permit a different shift a_p on each local block. The global rank and quadratic contrasts are the products of their local contrasts. Thus both the rank defect and the log₂ tournament-count defect are nonzero **exactly** on the valuation box
```
       v_p(d) ∈ {a_p+1,a_p+2} for every selected prime p.
```
There is no cancellation from G−C_0 inside the box: the ratio of the quadratic to the cycle contrast is the product of the strictly greater-than-one local ratios, and they have the same sign. The sign switches when crossing any one coordinate from its first shell to its second. The first detector is the product of p^(a_p+1), and it vanishes again when *any* selected prime is over-resolved. Taking a_3=2 places the two ternary windows exactly at 27 and 81. These are signed mixed returns, not a proof of integer Collatz descent or an equality of the underlying tournament tilings.
