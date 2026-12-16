# The upper half of the Lean multiplication table is exact in every carry window

The [single-carry table](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4ca4441499365df883c30f78dcf199cc2cbfeeae/sources/bombieri-lang-single-carry-exact-algebraic-gate.md) classifies the relation gate when only two terms can occupy an exponent. The [individual prime-power fence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1c867565744ad8ee57e331404e14a93e3ce427cc/sources/bombieri-lang-coefficient-gate-all-window-valuation-fence.md) works without that restriction. Here is a complementary *archimedean all-window theorem* that still detects actual multiplication-table holes.

Let H=2^g and M=H−1, with g≥3, and use the original individual algebraic-coefficient gate: each coefficient admits a nonzero integer polynomial of coefficient mass at most H. Take X=t and Y=Ct^D with C a positive integer and 2≤D≤g. For **C>M²/2+1**, there is an admitted relation, with any number of equal-exponent terms, **if and only if** C=uv for integers 1≤u,v≤M. In fact the impossibility proof does not need a degree cap at all. Thus high missing entries are not rescued by extra carries or by adjoining algebraic coefficients. The largest possible C at any degree is M², and the second largest is M(M−1).

## What the coefficient gate says at infinity

For a nonzero admitted coefficient `a`, strip powers of T from a source polynomial. Its leading and constant coefficients have absolute value at most M (both are nonzero and the combined mass is at most H). The triangle inequality on the two reversed identities gives
```
1/M ≤ |σ(a)| ≤ M
```
for every complex embedding σ. For example, if |σ(a)|≥1, the leading term is bounded by the sum of the other terms, at most (H−1)|σ(a)|^(deg−1). Apply the argument to 1/a for the lower bound. By Gauss's lemma the absolute leading and constant coefficients of its primitive minimal polynomial are also at most M, because they divide the respective endpoints of a primitive integer multiple. No statement about the entire mass of that factor is needed.

Two useful rigidity consequences for M≥7 are:
* If all conjugates have magnitude <2/M, the coefficient is rational: otherwise the nonzero integral constant coefficient of its minimal polynomial would have magnitude <M(2/M)²<1. A nonzero rational this small has numerator ±1, since its reduced denominator is at most M.
* If all conjugates have magnitude >M/2−2/M, greater than √M for M≥7, the coefficient is also rational: otherwise the primitive constant term, the leading coefficient times the product of the roots, would exceed M. Such a rational is an **integer** if its magnitude exceeds (M−1)/2, also true here; a reduced denominator ≥2 would bound its magnitude by (M−1)/2 because numerator plus denominator is at most H. This last rational bound again follows by endpoint divisibility of its linear factor.

## The common residual register cannot terminate at a hole

A nonzero vanished polynomial has a nonzero equal-exponent block. After substituting Y=Ct^D, strip its lowest factor C^j; the block gives
```
a_r C^r+…+a_0=0,      a_r≠0.
```
Fill missing places by zero. For every conjugate, the lower terms imply |σ(a_r)|<M/(C−1)<2/M. After negating the block if needed, a_r=1/b with b≤M. Begin Horner evaluation at residual n/b=1/b.

Suppose the residue just above the next digit is n/b, n=±1. All processed digits are rational, so the residual is the same in every conjugate. The remaining lower digits force the next digit to be within M/(C−1) of −Cn/b in *every* embedding. Consequently its conjugate magnitudes exceed M/2−2/M, and by the second rigidity fact the digit is an integer k of magnitude ≤M. The next residual is (Cn+bk)/b. At a nonterminal position its numerator has magnitude <bM/(C−1)<2; at the terminal position it is zero. If it ever is zero, b divides C and C/b≤M, exactly the multiplication-table factorization. Otherwise the residual remains in the two live states ±1/b and cannot terminate. This proves necessity independently of the length of the block.

Conversely if C=uv use Y/v−uX^D, with both coefficients admitted by linear polynomials and degree D. As a small concrete example, at g=4 and D=2, C=224 cannot be detected even though a three-term block fits: 224 lies above 15²/2+1, and its closest positive factor split uses 14 and 16. By contrast 225 and 210 both pass.

This prices a specific source coefficient gate through an actual common integer carry; it does not identify all lower table holes or the general relative-height theorem.
