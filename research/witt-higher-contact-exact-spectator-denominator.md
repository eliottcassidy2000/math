# Exact spectator-head denominator of higher Witt contact

The [higher contact ladder](https://github.com/eliottcassidy2000/math/blob/7a7b93ad79d2448f373ea98b81d2c769f160f4b5/research/witt-higher-third-sector-contact-jet-ladder.md) recovers successive powers of the head from higher digit comparisons. Here is the exact price of that basis change along the spectator head divisor, after stripping the explicit monomial factors on the ratios. This is one local overlap budget, not a bound on the two original slot degrees.

Let p be odd, 1≤r<p, and let v=V_0. Work over the discrete valuation ring at v=0 with other spectator coordinates generic. For U=[z], X=V+_W U, put Δ_i=X_i−V_i. The r-by-r Taylor matrix T uses columns z^1,...,z^r and rows Δ_2,...,Δ_(r+1). Write S(k,j) for a Stirling number of the second kind. Then
```
ord_v det(T) = (p−1)r(r+1)/2.
minimal uniform denominator exponent for T^−1 = pr−1.
denominator exponent of row j of T^−1 =
    max { pk−j : j≤k≤r and S(k,j)≠0 mod p }.
```
Row j reads z^j. No negative denominator is implicit: the set includes k=j. Both the determinant and the inverse denominator statements are exact; the determinant's valuation is not the price of reading a single contact.

## Change the Taylor parameter, then specialize

Through order r, the first Witt carry is
```
w=Δ_1=v^p f(z/v),   f(t)=sum_(k=1)^r (−1)^k t^k/k,
f^−1(t)=exp(−t)−1 mod t^(r+1).
```
The identities are characteristic-p identities in the truncated ring because r<p. The w-to-z substitution is well-defined over the fraction field.

Claim: the Taylor matrix H of Δ_2,...,Δ_(r+1) in w is integral at v=0 and has nonzero reduced determinant. Use the ghost recursion of the earlier note. For row n≥2, the i=0 contribution in z is a sum of terms proportional to v^(p^n−k) z^k. After substituting z=v f^−1(w/v^p), its coefficient at w^l is divisible by v^(p^n−pl), which has positive exponent for l≤r. It therefore vanishes after reduction. All terms with i≥1 use only the earlier Δ_i and polynomials in V_i with unit denominators j, j≤r<p, so induction proves integrality. The reduced recursion starts with Δ_1=w and the independent generic spectator variables V_1,V_2,... . For its initial entry [w]Δ_2=−V_1^(p−1). For each succeeding size s, the coefficient of V_s^(p−s) in the new determinant comes only from its last entry, where it is ((−1)^s/s)([w]Δ_s)^s times the preceding determinant. These first coefficients are nonzero: V_1=1,V_i=0 for 2≤i<s is a certificate that [w]Δ_s=−1. This also proves H is unimodular over the v-local ring.

If B is the matrix of w^j in z, T=HB. The diagonal entries of B are (−v^(p−1))^j, giving the determinant order. Also T^−1=B^−1 H^−1, and multiplication by an integral unimodular matrix preserves the minimum valuation of the entries of a given row, in both directions. The entry in row j, column k of B^−1 is
```
[w^k] (v(exp(−w/v^p)−1))^j
     = v^(j−pk) (−1)^k j! S(k,j)/k! .
```
Factorials are units. This proves the rowwise price formula. In row 1 the k=r term is nonzero, independently of p, giving the uniform maximum pr−1; the last row costs exactly (p−1)r.

For p=5,r=2 the determinant has v-order 12, but recovering the first and second powers costs v^9 and v^8, respectively. At p=7,r=3 the determinant order is 36 and the row costs are 20,19,18. In the genuine overlap for e≥r+2 these raw coordinate comparisons read t-orders e,...,re after the same change, as in the contact-ladder theorem. The v-adic bookkeeping is a second filtration and does not change t-order at a generic spectator. Ratio normalization introduces explicit diagonal factors, and any other overlap divisor or globally binding slot cap must still be handled separately.
