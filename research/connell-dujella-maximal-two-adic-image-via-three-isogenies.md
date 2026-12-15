# The Connell–Dujella torsion curve reaches the full marked 2-adic image

**Result.** The first curve on [Dujella's C₂ × C₈ page](https://web.math.pmf.unizg.hr/~duje/tors/z2z8.html) has 2-adic Galois image equal to the pointwise stabilizer of its rational marked C₈ × C₂. Consequently the [joint Smith valuation law](https://github.com/eliottcassidy2000/math/blob/92e2a4ce2e03792f99e5ed387cb56bdc6055fa55/research/marked-two-adic-frobenius-exact-smith-law.md) is the actual prime-density law for this curve at every finite precision, with determinant congruence imposed.

## Mod 8 and the kernel question

Choose the Tate module basis with e₁/8 and e₂/2 the rational marks. Modulo 8 the image lies in the 16 matrices [[1,b],[0,d]] with b even and d odd. At p=89 the 2-primary group is C₂ × C₁₆, so the first Smith exponent is one. Since d=1 mod 8 there, b has valuation one. This generates the four-element determinant kernel, and the Weil pairing gives surjectivity onto the cyclotomic determinant. Thus the mod-8 image is the whole marked stabilizer.

It remains to fill the kernel mod 16. For any Frobenius with F=I mod 8, put A=(F−I)/8 mod 2. For each line L in E[2] with nonzero vector v, the quotient isogeny E → E/L changes the local lattice by adjoining a half of a primitive lift of v. In a basis with v first, the lower-left entry of F−I is divided by two, the upper-right is doubled, and the diagonal entries are unchanged. Hence the first Smith exponent on E/L equals two precisely when A v is not in L, and is at least three otherwise.

The three probes evaluate q_A(v)=det(v,A v) on the three nonzero vectors in F₂². This linear map M₂(F₂) → F₂³ is onto with kernel exactly the scalars: a linear map preserving all three lines is scalar. Its values in coordinate order are c,b,a+d+b+c for A=[[a,b],[c,d]]. The missing scalar is tested by the first Smith exponent on E itself: if F=I mod 8 and the three probes vanish, A=I exactly when that exponent is three.

## Arithmetic certificate

Write Y=y+x/2; then Y²=x³+ux²+ax+b with u=1/4 and a,b the original long coefficients. Order the rational roots as −4581539664, 2346026160, and 8942054015/4. Translating at root x₀ gives Y²=X³+αX²+βX with α=3x₀+u and β=3x₀²+2ux₀+a. The quotient by (0,0) has equation Y²=X³−2αX²+(α²−4β)X.

| Good prime | First exponent on E | Probe word |
|--:|--:|:--|
| 73 | 3 | 111 |
| 521 | 3 | 100 |
| 1049 | 3 | 001 |
| 1409 | 3 | 000 |

The first three words span F₂³. The fourth Frobenius gives the nonzero scalar. Thus the level-16 kernel image in M₂(F₂) is all four dimensions. The [exact replay](https://github.com/eliottcassidy2000/math/blob/650d3b2f70e88ecfce85380bd6adb1b8dda5e2ee/research/connell-dujella-maximal-two-adic-image-via-three-isogenies.js) checks the needed point counts and group exponents, including the reduction at 89. In the monic model, the computation kills the odd part of every point, then finds the largest remaining order by doubling.

For n≥3, (I+2^n B)² = I+2^(n+1)B mod 2^(n+2). Squaring fills each successive congruence kernel from the preceding full kernel. The image is closed, so surjectivity to every finite truncation proves full equality with the marked stabilizer.

## Consequence and scope

Finite Chebotarev now applies to every truncation of the actual image. Conditional on any fixed odd prime residue p≡u₀ mod 2^N allowed by the marking, the proportions of conditions on the two Smith exponents up to N equal the matrix probabilities for determinant u₀ modulo 2^N. This concerns conjugacy-invariant events, not the distribution of basis-dependent coordinates chosen for each prime. It gives the all-order local law for this one curve. No uniform error term in N, no global height bound, and no corresponding assertion for every curve with this rational torsion are claimed.

**Reusable transfer:** the [determinant/Smith atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/marked-local-tests/dyadic-frobenius-smith-shells.md) separates total size from individual lifts. Three quotient tests reveal all non-scalar directions and one original-lattice test supplies the direction invisible in every quotient.