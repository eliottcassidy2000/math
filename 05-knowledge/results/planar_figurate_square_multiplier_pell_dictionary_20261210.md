# Exact square-multiplier dictionary for triangles, squares, and hexagons
December 10, 2026. The [simplex slot obstruction](simplex_diagonal_prime_power_multiplier_all_dimensions_20261210.md) shows that a square multiplier of a positive triangular number cannot have a prime-power base, but the mixed base \(6\) gives \(1\mapsto36\). The entire dimension-two exception has a Pell description. Hexagonal numbers are one parity slice of that description; actual squares give the unrestricted homogeneous family.

Let \(\operatorname{Tri}(n)=n(n+1)/2\), \(\operatorname{Hex}(n)=n(2n-1)\). Fix a positive triangular input \(\operatorname{Tri}(n)\) and write \(y=2n+1\). Define integer polynomials \(C_j(y),S_j(y)\) by
\[
 C_j+S_j\sqrt{y^2-1}=(y+\sqrt{y^2-1})^j,\qquad j=0,1,\ldots.
\]
Equivalently \(C_j=T_j(y)\) and \(S_j=U_{j-1}(y)\) for the Chebyshev polynomials and \(j\ge1\). All square multipliers of this input are exactly \(q^2=S_j(y)^2\), with output index \((C_j(y)-1)/2\). Use \(j\ge2\) for strict multiplication. If the input is hexagonal, use \(y=4n-1\) instead: the **hexagonal-to-hexagonal** multipliers are exactly the odd powers \(j=3,5,\ldots\) of the Pell unit, with base \(q=S_j(y)\) and output hexagonal index \((C_j(y)+1)/4\).

## Exhaustiveness and the two parity filters

A triangular identity gives \(x^2-(y^2-1)q^2=1\), where \(x=2a+1\) is the output center. For any positive solution with \(q\ge1\), inversion by \(y-\sqrt{y^2-1}\) sends it to
\[
 (x',q')=\bigl(yx-(y^2-1)q,\ yq-x\bigr).
\]
Here \(x'>0\), \(0\le q'<q\): use \((y-1)q<x\le yq\), and \(x>\sqrt{y^2-1}\,q\). The descent ends at \((1,0)\), giving the stated exhaustive list. Conversely \(C_j(y)\) is odd because \(y\) is odd; the norm equation then gives a triangular index. More precisely \(C_j(y)\equiv y^j\bmod4\), by expanding the unit product and using \(y^2-1\equiv0\bmod8\). The companion recurrence gives \(S_j(y)\equiv j\bmod2\). Since \(\operatorname{Hex}(n)=\operatorname{Tri}(2n-1)\), its center is exactly the triangular center \(3\bmod4\). For such an input, \(C_j(y)\equiv3\bmod4\) if and only if \(j\) is odd. This proves, in particular, that no even-base square multiplier ever carries a positive hexagonal number to another.

For a direct prime-factor explanation, if \(j=2r\), then \(S_j=2C_rS_r\), exhibiting an odd factor \(C_r\ge3\) alongside 2. If \(j=2r+1\ge3\), the identity
\[
 S_{2r+1}=S_{r+1}^{\,2}-S_r^{\,2}
          =(S_{r+1}-S_r)(S_{r+1}+S_r)
\]
comes from multiplying units (or the Chebyshev recurrence). The factors are positive odd and relatively prime, since consecutive \(S_r\) are coprime by their recurrence. Both are greater than one: \(S_{r+1}-S_r\ge 2y-1\) for \(r\ge1\). Thus the odd bases split into two nontrivial coprime factors. This is an exact two-factor amplification for dimension two, not a conjectural Pollock-type covering argument.

## First nontrivial rails

* Triangular \(j=2\): every base \(q=2y\equiv2\bmod4\), \(q\ge6\), occurs. The source index is \((q-2)/4\) and output index \(q^2/4-1\). For \(q=6\), this is \(\operatorname{Tri}(1)=1\mapsto\operatorname{Tri}(8)=36\).
* Triangular \(j=3\): \(q=4y^2-1=(2y-1)(2y+1)\), with output center \(4y^3-3y\). At \(y=3\), \(q=35\), and \(1\mapsto1225\). This is also the first hexagonal rail, since \(\operatorname{Hex}(1)=1,\operatorname{Hex}(25)=1225\).
* For squares, a fixed input \(n^2\) has all square multipliers \(q^2\) via \(n\mapsto qn\), and no nonsquare positive integer multiplier (compare prime valuations of a ratio of squares).

The three planar figurate families thus make three distinct arithmetic rules: a full Pell orbit, its odd-step slice, and an unrestricted dilation. They need not be treated as the same type of self-similarity just because all three are quadratic.
