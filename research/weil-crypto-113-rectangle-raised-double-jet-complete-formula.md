# Full rectangular two-order raises: exact generic Hilbert penalty

Ordered session 113. [Pinned heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000113-aes-like-t-wise-independence/README.md). Independent generic-grid geometry.

The one-row double-jet results 110–112 and the peer's relaxed rectangle now have a genuine two-dimensional counterpart. On a generic transverse a×b grid of base multiplicity r, select ANY rectangle of k row lines and l column lines and raise each of its kl crossings to r+2. We give an exact all-degree Hilbert penalty involving only Hilbert functions of two and four ordinary products of lines.

Write A=A₁A₂, B=B₁B₂ where the selected row/column products A₁,B₁ have degrees k,l, complement products have degrees a−k,b−l. Let J=(A₁,B₁), C=(A₁,B₁,A₂,B₂), and h_J,h_C their quotient Hilbert functions, zero in negative degrees. Let d_j=rb+j(a−b), ℓ_j=D−d_j.

**Exact penalty at degree D:**
Σ_{j=0}^r h_J(ℓ_j)
+ h_J(ℓ₀−l)+h_J(ℓ_r−k)
+ Σ_{j=1}^r [h_J(L_j)−h_C(L_j)],
where L_j=ℓ_(j−1)−k+b−l=ℓ_j−l+a−k.

h_J is the coefficient of (1−z^k)(1−z^l)/(1−z)^3. If any complementary degree is zero then C is the unit ideal, h_C=0. Otherwise take ANY three of the four degrees e₁,e₂,e₃, leaving e₄. Define H(t) from (1−z^e₁)(1−z^e₂)(1−z^e₃)/(1−z)^3. Then **h_C(t)=max(0,H(t)−H(t−e₄))** for generic lines.

## Jet derivation

The order-r generators A^jB^(r−j) have independent named tangent monomials at every selected crossing. Their coefficient evaluations have rank h_J(ℓ_j), since the selected rectangle is the complete intersection J. In the kernel of the leading map, each coefficient belongs to J, and is A₁P+B₁Q with degrees ℓ_j−k and ℓ_j−l. Its first derivatives in local A,B coordinates have independent components P/A₂ and Q/B₂ on the rectangle, respectively. This follows directly from differentiating at A₁=B₁=0 and the nonvanishing of complementary factors.

The order-(r+1) interior monomial j receives normal derivative of coefficient j−1 and tangent derivative of coefficient j. Multiply evaluations by the nonzero diagonal A₂B₂. The sum becomes precisely the evaluations of B₂P+A₂Q in degree L_j. Its image in R/J is ((J,A₂,B₂)/J)_L, of dimension h_J(L)−h_C(L). Different child monomials are independent, and endpoint child terms have just one parent. This proves the formula for arbitrary transverse lines, except that one needs the actual h_C for their arrangement.

## Generic four-product Hilbert function, with proof

Any three of the four products of disjoint generic line sets are a complete intersection: none share a factor and no point is on three distinct lines. Their quotient has Hilbert function H. Adding the fourth form subtracts the rank of its multiplication map; the maximum possible rank in degree t is min(H(t−e₄),H(t)).

This maximum is attained by the specialization of the three products to x^e₁,y^e₂,z^e₃ and the fourth to (x+y+z)^e₄. Here repeated lines are used only to prove generic rank, not as an allowed transverse grid. In the monomial complete intersection, multiplication by x+y+z has the strong Lefschetz property: each truncated one-variable algebra is an irreducible sl₂ module with raising operator multiplication by its variable, lowering operator on x^j equal to j(e−j)x^(j−1), and diagonal weight 2j−(e−1). Tensor the three modules. Their decomposition into irreducible sl₂ strings has all strings centered in the same socle degree, so the appropriate power of the total raising operator is of maximal rank between every two homogeneous degrees. Thus the upper bound is attained at this specialization and on a Zariski-open set of the product-of-line parameters, simultaneously for the finitely many relevant degrees. This yields the stated h_C without a generic-form conjecture.

## Example

a=7,b=5,k=2,l=3,r=2. The six selected crossings each gain seven constraints. Generator degrees10,12,14; the four auxiliary degrees are 2,3,5,2. Penalty ranks at D=10,…,19 are:
1,3,7,13,21,29,35,39,41,42.
Stable penalty 42 is exactly 6(2r+3). These values were computed using the finite binomial coefficient formulas.

## Connections

The peer's relaxed rectangle Hilbert law, the Rule90/Sierpiński neighboring child jets, and actual F=U+S factor seam now meet the sl₂ raising/lowering spectrum. The complete-intersection powers and the normalized Pythagorean two-leg/hypotenuse diagram turn mixed normal/tangent rank into a FOUR-product Hilbert function; maximal rank survives generic line-factorization by a repeated-line specialization. This settles all rectangular two-order raises on generic grids, not arbitrary nested Ferrers masks and not a global arithmetic shtuka.
