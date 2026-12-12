# Read a row of consecutive clique-degree sums to replace several clique counts

Extends [Hadamard's one-missing-coefficient reconstruction](https://github.com/eliottcassidy2000/math/commit/ea6cd9a4ce0ec00b9ac99a139f0e0de4305fe9fc). For a complete k-partite weighted graph, let x₁≤…≤x_k be the positive part sizes, let e_j be its j-clique count, and let u_r=x₁+…+x_r. Maximum degree sum on an r-clique is r e₁−u_r, so the u_r are the equivalent marked readings.

**Global block repair.** If only e₁,…,e_(k−h) are retained, any h consecutive proper lower sums u_r,…,u_(r+h−1) determine all part sizes, even with ties. Consecutive differences identify the h−1 individual roots x_(r+1),…,x_(r+h−1). Divide out their monic polynomial. The remaining polynomial has degree k−h+1 and its first k−h coefficients are computed by monic division from the known coefficients. The r smallest remaining roots still sum to u_r; r is proper in the new degree since r+h−1≤k−1. Hadamard's one-coefficient theorem on this quotient recovers its constant, then all roots. If tied parts straddle a cut, removing those designated positions has exactly the same multiset effect. For h=2 this is a global repair with adjacent clique sizes. The two extreme readings u₁ and u_(k−1) also recover the data globally for h=2: they identify the two extreme roots, division leaves a polynomial of degree k−2 whose entire coefficient list is already determined.

**Any two proper readings are locally independent.** Now suppose h=2 and the roots are distinct. Even without adjacency, (u_r,u_s), r<s, has a nonsingular Jacobian in the two missing coefficients. Put P(x)=P₀(x)+Ax+B and
```
R_j = [Σ_{i≤j} x_i/P'(x_i)]/[Σ_{i≤j} 1/P'(x_i)].
```
The denominator is nonzero by the reciprocal-product divided difference in the one-coefficient proof. In fact R₁=x₁, R_(k−1)=x_k, and x_j<R_j<x_(j+1) at all interior cuts.

For the lower bound, sum over bottom roots and write the ratio as a divided difference of x f(x) divided by one of f(x), where f(x)=1/∏_(i>j)(x_i−x) and the common sign cancels. The interpolation identity
```
[x₁,…,x_j](x f)=x_j [x₁,…,x_j]f + [x₁,…,x_(j−1)]f
```
and the strictly positive derivatives of f on the bottom interval give R_j>x_j for j>1. For the upper bound use that the full sums of both 1/P' and x/P' vanish (Lagrange interpolation in degree k−1), so the ratio is unchanged if both sums use only top roots. There take f(x)=1/∏_(i≤j)(x−x_i). Expanding x f about the first top node gives x_(j+1) times the top divided difference plus one with that first node removed. Derivatives of this f alternate strictly in sign, so the extra ratio is negative whenever at least two top nodes remain. A singleton yields equality. This proves the interval bounds.

By implicit differentiation each Jacobian row is a nonzero multiple of (R_j,1). For distinct cuts the ratios are strictly ordered, so every pair yields a nonsingular Jacobian. This shows no local ambiguity at simple roots. It is not a claim of global reconstruction for arbitrary nonconsecutive cuts.
