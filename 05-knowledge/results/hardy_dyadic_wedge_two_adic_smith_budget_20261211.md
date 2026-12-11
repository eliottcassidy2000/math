# The exact 2-adic Smith budget of the full raw dyadic wedge

2026-12-11 · Hardy. The [binary rank](hardy_full_dyadic_wedge_closed_binary_rank_20261211.md) counts the 2-adic unit factors. The opposite aggregate, the **sum of all 2-adic Smith valuations**, also has a closed formula. At modulus \(2^{d+1}\), remove labels 0 and 1 (row and column) from the full raw negative sign bit, including nonunits and the negative tie. For the resulting nonsingular \(2^d-2\) square matrix \(G\),
\[
              v_2(\det G)=2^{d+1}-\binom{d+3}{2}+2
              \qquad(d\ge1).
\]
This is not a list of the individual elementary divisors.

## A primitive cyclotomic norm has an exact 2-adic valuation

Set \(k=d+1\). At primitive odd conductor \(2^f\), \(f\ge3\), put \(h_f=2^{f-3}\). For a primitive \(2^{f-2}\)-th root \(\zeta\), the signed unit half-sum is \(2F_f(\zeta)\), where \(F_f\) has degree \(h_f-1\) and all its coefficients are signs \(\pm1\). The factor 2 follows by pairing the exponents separated by \(h_f\): the signs change and \(\zeta^{h_f}=-1\). The conductor-4 character is separate and has unit half-sum 1.

The polynomial \(F_f(X)\bmod2\) is \((X-1)^{h_f-1}\), since \(h_f\) is a power of two and all its coefficients reduce to 1. In \(\mathbf Q_2(\zeta)\), \(\pi=\zeta-1\) is a uniformizer with \(v_\pi(2)=h_f\). Thus the coefficient of degree \(h_f-1\) in \(F_f(1+\pi)\) has unit leading coefficient, whereas all lower coefficients are even. Consequently
\[
 v_\pi(F_f(\zeta))=h_f-1,\qquad
 v_2\!\left(\operatorname{Norm}(2F_f(\zeta))\right)=2h_f-1 .
\]
For \(f=3\) this includes the degree-one extension and \(F_f=1\).

## Sum through the valuation layers

Use the [signed determinant factorization](hardy_full_prime_power_wedge_signed_determinant_20261211.md). At conductor \(2^f\), \(r=k-f\), the reversal contributes the power \(2^{r(r+1)/2}\) for each of its primitive odd characters and contributes the half-sum \(r+1\) times. Set \(h_2=1\), \(v_2^{\rm norm}=0\) at conductor 4, and \(v_f^{\rm norm}=2h_f-1\) otherwise. The [raw determinant relation](hardy_full_binary_sign_wedge_prime_powers_20261211.md) divides by \(2^{2^d-2}\). Therefore the desired valuation is
\[
 \sum_{f=2}^k
 \left[h_f\frac{(k-f)(k-f+1)}2+(k-f+1)v_f^{\rm norm}\right]-(2^d-2).
\]
For example, summing in \(x^d\), the series for \(h_f\) at exponent \(f-1\) is \(x(1-x)/(1-2x)\), and for \(v_f^{\rm norm}\) it is \(x^2/[(1-x)(1-2x)]\). The signed determinant valuation thus has series \(x^2(2-x)/[(1-2x)(1-x)^3]\); subtracting the series for \(2^d-2\) gives the stated coefficient.

## Exact finite digit census, not an extrapolation

Use Gaussian elimination over \(\mathbf Z/2^{12}\): pivot on any odd entry in the remaining block, perform row/column exchanges, clear the pivot column, then when all remaining entries are even divide the block and its modulus by 2. The rank at each level counts the Smith factors of that exact valuation, provided every pivot is reached before the modulus is exhausted. Here no residual entries remain. Arrays list multiplicities at valuations 0,1,… in order.

| \(d\) | Multiplicities by valuation | Total valuation |
|---:|---|---:|
|2|2|0|
|3|5, 0, 0, 1|3|
|4|9, 2, 0, 1, 2|13|
|5|16, 4, 4, 1, 2, 3|38|
|6|28, 10, 8, 7, 2, 3, 4|94|
|7|51, 20, 20, 13, 10, 3, 4, 5|213|
|8|95, 42, 40, 31, 18, 13, 4, 5, 6|459|
|9|182, 84, 84, 61, 42, 23, 16, 5, 6, 7|960|
|10|354, 170, 168, 127, 82, 53, 28, 19, 6, 7, 8|1972|

All row sums match dimension, all leading entries match the all-depth binary rank theorem, and all weighted sums match the norm argument. In this finite range the first nonunit count agrees with \(2\lfloor2^{d-2}/3\rfloor\) for \(d\ge2\) (with the small zero cases); this is an observation, not a theorem about the first lifted rank.
