# No zero-first-coefficient endpoint ties stay on the square-root scale

In the [square-root endpoint coordinates](gauss-pascal-endpoint-quantized-square-root-constants.md), the branch L₃=0 cannot occur with Δ=O(√q) for q→∞. Consequently the lower limit for **both** endpoint signs is at least 1/√108, rather than 1/22. No attainment is asserted.

## Rational square obstruction

If L₃=0 remains on this scale, take a subsequence with fixed positive odd ell=L₂. Put t=6B. Then E=9B−13, C=D−8B+12 and D=(ell−3t²+162t−1176)/80. The coefficients L₁ and L₀ are rational polynomials in t of degrees four and six. The trace equation is quadratic in P=q/6, so
```
   G(t) = L₁(t)²−4ell L₀(t) = (2ell P+L₁(t))².
```
The right-hand root takes values in a fixed rational lattice as t ranges over integers. The leading coefficient of G is a nonzero rational square. The polynomial part S of its formal square root at infinity is a rational polynomial of degree four, and |√G(t)−S(t)|=O(1/|t|) with positive leading sign. Because S(t) is also in a fixed rational lattice, any unbounded sequence of such rational squares forces G=S² as polynomials.

## One mod-7 test excludes every positive level ell

Assume G=S² and take the sign of S matching L₁ at degree four. Work over the rational numbers with denominators prime to 7. The leading coefficient of L₁ in t is a 7-unit; the coefficients of S are in this ring, either by the leading-coefficient recursion for its square or by the multiplicativity of the minimum coefficient valuation. If ell is nonzero modulo 7, a single evaluation contradicts the square:
```
ell mod 7     1  2  3  4  5  6
t mod 7       2  2  6  1  6  1
G(t) mod 7    5  3  5  3  3  5
```
If ell is zero modulo 7, use the equation before reduction:
```
  (L₁−S)(L₁+S)=4ell L₀.
```
The leading coefficient of L₁+S is a 7-unit. Polynomial division therefore shows that (L₁−S)/ell has coefficients integral at 7. Reducing the divided equation shows that L₁ modulo 7 would have to divide L₀ modulo 7: indeed S≡L₁. In this residue class the two polynomials are
```
L₁ = t⁴+2t³+t,
L₀ = t⁶+6t⁵+6t⁴+2t³+5t².
```
The remainder is 5t³+t²+2t, nonzero. This rules out the last class too. Since fixed positive ell forces |t|→∞, the square-root lattice obstruction applies to every putative zero-first-coefficient sequence. The surviving nonzero first coefficient has size at least 6 and gives the claimed normalized lower bound by the earlier quantization.

The test uses two readings at the same prime: nonsquare values when the defect is a unit, and the divided polynomial when the defect vanishes. This is specifically a formal Pascal endpoint result, not a consecutive-prime claim.
