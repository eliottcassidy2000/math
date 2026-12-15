# Exact width for only the first and mth moments on a unit coset

[Shannon's ternary 9–9–27 calculation](https://github.com/eliottcassidy2000/math/blob/fd7e0c8b3b0f218fc3f1ddf9c8926cfbf772842d/research/roth_exact_sparse_higher_moment_lattice_and_ternary_9_9_27_20261215.md) treats the square and fourth reads individually and jointly. The following gives a closed sharp width for the sparse two-row problem, not merely membership above the generic binomial seed bound.

**Theorem.** For m≥2, x in any unit coset a+p^r Z_p (r≥1), the positive lengths N on which P₁=P_m=0 are exactly the multiples of p^(2r+v_p(m)), except that on the odd dyadic coset (p=2,r=1) with m odd the lengths are precisely the even ones. In the generic case, two marked entries suffice to vary during the lift.

## Odd primes

Scale by the unit a and write x=1+qz with q=p^r. Let f(z)=(1+qz)^m, c₁=f(1)−1, A=1−c₁/q, and g=2r+v_p(m(m−1)). The first read sets S=sum z=−N/q. Now
```
P_m = NA + p^g sum G(z),    G(z)=(f(z)−1−c₁z)/p^g.
```
The coefficient of z² in G is a unit c. For terms of degree j≥3, the valuation after division is at least r(j−2)−v_p(j!). This is positive except possibly for p=3,r=1,j=3, where it is nonnegative. Thus G is an integral polynomial with reduction c(z²−z), possibly plus d(z³−z) at that ternary case. Its values there are still just the quadratic, but derivatives gain the common constant −d. It is the difference of two derivatives that the lift needs. Also the expansion of c₁/q gives A=1−m plus a term divisible by p^(r+v_p(m(m−1))), so v_p(A)=v_p(m−1).

Necessity is v_p(N)≥g−v_p(A)=2r+v_p(m). At that least N the target T=−NA/p^g is a unit while the required S is zero modulo p. Choose a,b in F_p with 2c(a²+b²)=T; every element is a sum of two squares, since two translated sets of squares have sizes (p+1)/2. Relabel so a is nonzero. Seed the four residues a,−a,b,−b and pad with zero z entries. The two chosen marks ±a have distinct derivatives of G (difference 4ca, with the common ternary offset canceling). The map (∑z,∑G(z)) therefore lifts by its unit determinant. Concatenation handles multiples.

## Dyadic depth at least two

Use the same definitions, g=2r+v₂(m(m−1)). Now G=c·binom(z,2)+2H(z), with c an odd 2-adic integer and H an integral polynomial. This follows from the quadratic coefficient and the bound r(j−2)−v₂(j!)≥1 for j≥3. For A the tail after 1−m has valuation at least r−1+v₂(m(m−1)), so again v₂(A)=v₂(m−1). The same lower bound follows since G is integer-valued.

At the minimum N the requested S=−N/q is divisible by four and T=−NA/2^g is odd. Start at (1,−1,S,0,…,0). The sum is exactly S and the G sum is odd. Mark 1 and a separate zero, preserving their sum by shifts (+2h,−2h). As a polynomial of the displacement u, G(1+u)+G(−u)−G(1)−G(0) has integral coefficients and odd linear coefficient: its binomial part is cu²+cu, and H contributes only even terms. Setting u=2h and dividing by 2 gives reduction h and an odd derivative, so one-variable Hensel reaches T exactly.

## The entire odd dyadic coset

If m is odd, pairs x and −x prove the exception, and P₁ still enforces even N. If m=2l, every odd x satisfies x^m≡1 modulo 2^J where J=3+v₂(l)=2+v₂(m), giving the stated necessity. At N=2^J start with N/2 pairs and preassign two positive members equal to 3. The exchange {3,3}→{1,5} preserves P₁ and changes P_m by Δ=1−2·3^m+5^m. By the elementary odd-power valuation formula, v₂(Δ)=J: both 3^m−1 and 5^m−1 have valuation J, but the former occurs with coefficient 2. Hence −Δ/2 matches the forced residue N/2 modulo 2^J for the sum of the positive members' mth powers. Fill every other positive member with 1 except one adjustable x. Writing x²=1+8t, the map ((1+8t)^l−1)/(8l) is bijective on Z₂ (its first coefficient is one and all higher coefficients are even). This chooses the remaining member to make the paired P_m exactly −Δ, after which the exchange finishes. There is always room for the adjustable pair because N≥8.

The sparse result recovers the nine-slot ternary fourth read without a fourth-degree packet and predicts 27 for the sparse ternary cubic. It does not imply any corresponding joint square and fourth width, and the construction does not price integer height or change the released Roth rows.
