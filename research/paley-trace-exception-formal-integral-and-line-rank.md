# The missing Paley tensor direction is a digitwise integral

Use [Gauss's fixed-edge rank calculation](https://github.com/eliottcassidy2000/math/blob/91f7b7f8d273a8babe6b5c81850ba19d85328c22/research/gauss-paley-elliptic-completed-trace-characteristic-rank.md) and [Euler's arbitrary-erasure bound](https://github.com/eliottcassidy2000/math/blob/58c51c18be65820586431fe5f6c47a44b15a26e3/research/euler-paley-trace-characteristic-p-sharp-row-erasure.md). Let q=p^r≡3 mod 4, let h=(p−1)/2, and normalize the two marked endpoints to 0 and 1. In characteristic p the underlying polynomial box has monomials x^e whose base-p digits e_j are at most h.

Normalize the single missing functional, when 2^r≡−1 mod p, so that it evaluates 1 to 1. In ordinary monomial coordinates it is
```
Λ(x^e) = ∏_j 1/(e_j+1).
```
Thus it is the **formal integral in separate digit variables**, each with moments 1/(k+1). This is not an integral over F_p points. It is important not to combine the variables before evaluating the functional.

**Local rank theorem (r≥2).** Let L be any affine F_p line in F_q. Restrict the completed trace table to the allowed rows on L. These rows are linearly independent in characteristic p, **except** that in characteristic 3 the midpoint row c=1/2=2 is identically zero and must be dropped if present. In characteristic 3 this is the only zero row in the entire allowed table; the corresponding completed column is zero too. In particular the rank-one global drop does not remove any line data for p≥7, even in the exceptional case. The statement is finite and local, not an elliptic or BSD rank statement.

## Convert the functional to ordinary coefficients

In one digit, solve Tz=e_h from the bottom up as in Gauss's proof. The recurrence is the coefficient identity
```
(−1)^h (1−u)^h Σ_i z_i u^i = 1 mod u^(h+1).
```
Hence z_i=(−1)^h binom(h+i−1,i). In characteristic p this equals (−1)^(h+i) binom(h+1,i), because −h=h+1 mod p. The trace basis at exponent e=h−i is binom(h,i)(−x)^e. Dividing gives (h+1)/(e+1). Tensor over the digits, and normalize by the value on 1, obtaining the displayed formula. This calculation uses only denominators in 1,…,h+1, which are units.

## Exact restrictions to lines

Write a line as x=a+bz with z∈F_p and b≠0. The polynomials x^i (x^p)^j with 0≤i,j≤h restrict to polynomials in z of degree i+j with nonzero leading coefficient. Choosing one for each degree 0,…,p−1 shows the **full box** realizes every function on the line. It remains to see what the exceptional functional removes.

Let μ=1/2 and let g=x^p−b^(p−1)x−(a^p−b^(p−1)a). It vanishes on the line, and Λ(g)=g(μ). If the line omits μ, subtracting a multiple of g corrects any interpolant to Λ=0 without changing line values.

If the line goes through μ and p≥7, put y₀=x−μ, y₁=x^p−μ. Then g=y₁−b^(p−1)y₀. The polynomial y₁g lies in the digit box and vanishes on the line. The digitwise integral gives Λ(y₀ y₁)=0 and Λ(y₁²)=1/12, nonzero. Thus we can again correct any interpolant, even for a line containing μ.

In characteristic 3 there are only degrees 0 and 1 per digit, so the formal integral actually **is** evaluation at μ on the whole box. The exceptional functional occurs for every odd r, which is exactly the Paley parity here. The surviving polynomials vanish at μ. If the line contains μ, all other line values remain independently assignable because full-box interpolation can prescribe zero there from the outset. If it omits μ, the previous g correction applies. Removing either marked endpoint from the line just removes an evaluation requirement. At c=μ every output evaluates to zero, so the completed row is identically zero; the column conclusion follows from the symmetry of the completed polynomial kernel before restricting the row set.

The marked subtraction is analogous to the [A09 named map versus bare rank distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and to the [divisor incidence board](https://github.com/eliottcassidy2000/math/commit/b1ab43f9839b59323b803576b65e380fc56e13a1): the global tensor diagnosis does not tell which actual positions lose local function values until its missing direction is written in the comparison coordinates.
