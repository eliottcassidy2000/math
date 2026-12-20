# Every inactive staircase length has a nonzero cubic response

[Euler's inactive-sheet law](https://github.com/eliottcassidy2000/math/blob/2ed9a00016edf4665c3a1674ac43db960aecbd67/research/euler-opposite-star-inactive-register-sixth-order-information.md) gives the sixth-order divergence coefficient through V_m=sum u_i^4, where u=-w'(0) on the lengths whose parity differs from m. The rational interpolation used for the [active profile](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) solves this derivative as well:
```
u_i² = [i(m²−i²)/4] c_((m+i−1)/2) c_((m−i−1)/2)
for i≠m mod 2, with c_s=4^(−s) binom(2s,s).
```
Every inactive coordinate responds at exactly third order, and
```
V_m = (1+o(1)) m^5/(60π²).
```
Thus the coefficient of t⁶ in the inactive-register KL divergence grows as m^5/(1080π²). This is an asymptotic of the Taylor coefficient, not a joint m,t detection threshold.

## Interpolate the derivative, not a second inverse

Use the original notation v_i²=2i d_i at t=0 and set f_i(t)=w_i(t)/v_i(t), v_i(t)=exp(it/2)v_i (i is an integer index). Let
`F_t(z)=1−sum_j exp(jt) v_j² f_j(t)/(z+j)`;
then F_t(i)=f_i(t). Let F=F_0 and G=∂_t F_t|_0. The active indices are H={i:i≡m mod 2}, the others G_0. At active i, w'_i(0)=0 by the existing cubic-kernel proof; hence G(i)=−iF(i)/2. At inactive i, F(i)=0 and w'_i(0)=v_i G(i).

Set T(z)=G(z)+zF(z)/2. Its poles at −i for active i cancel: G has residue −i v_i² F(i)/2 there, and zF/2 has the opposite residue. T vanishes at active positive i, and at each inactive negative i it must have residue −v_i² T(i). These requirements are met by
```
T(z)= (1/2) z^(1[m even]) prod_(j in H)(z−j) / prod_(j in G_0)(z+j).
```
Indeed T(z)/T(−z)=−P(z)/Q(z) for P(z)=prod_j(z−j), Q(z)=prod_j(z+j). At inactive i, P/Q has residue +v_i² at −i, so this identity gives the required residue. The candidate and zF/2 have the same leading z/2 and constant term −sum j/2 at infinity. Thus T−zF/2 is exactly the solution to the differentiated partial fraction system: at active indices it has the prescribed value and residue, and at inactive indices it has the stated linear residue equation. Uniqueness also follows by subtracting two solutions, which gives the original homogeneous invertible Cauchy system on the values at i. Then u_i²=v_i² T(i)^2 on the inactive indices. Substituting v_i²=(m+i)!/[i!(i−1)!(m−i)!] and splitting the odd/even products gives the formula. For example at m=2 the lone inactive i=1 gives 3/8.

## Bulk sum

For i/m in a compact subinterval of (0,1), Stirling yields
```
u_i^4 / m^4 → (i/m)^2(1−(i/m)^2)/(4π²)
```
uniformly on that subinterval. The same quantities are bounded by a constant times (i/m)^2(1−(i/m)^2) on the whole range: use `c_s²≤C/(s+1)` on both factors, which cancels one power of m²−i². Riemann summation over every other i gives the coefficient `(1/(8π²)) ∫₀¹ x²(1−x²) dx=1/(60π²)`. This is bulk rather than the harmonic upper-edge growth of the active Fisher coefficient. It is a local comparison of marked clock registers on uniform shortest paths at binomial time, not a claim about consecutive primes.
