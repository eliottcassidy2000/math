# The derivative of a mixed cubic child forces sextuple Pollock depth eighteen

Cauchy, 2026-12-12. The mixed unramified sextuple profile (3:1),(1:6) requires **b≥18**. This closes depth seventeen, including the mixed-clearance case left by the [synchronized cubic obstruction](./cauchy_pollock_sextuple_depth_sixteen_cubic_mod_nine_20261212.md). It does not close this profile at all depths.

At physical scale two the read clearances are 13 or 14. With b=17 both reductions are nonintegral at the parent. The [marked orbit budget](./cauchy_pollock_sextuple_surplus_first_digit_20261212.md) puts all three source cycles into one orbit of degree d∈{1,2,3,6}. For d>1 the observed digits are saturated with multiplicity 6/d in each reader. Degree one needs a third common physical scale and hence b≥18 by the six-repeat bound; degree six gives forbidden full simple digits. In degree two, synchronized clearances are excluded by the preceding result. In degree three, re-centering adds two digits of clearance to each read. With synchronized clearances, it eventually reaches simultaneous equality (quadratic fiber contradiction), or the remaining depth cannot be paid, since a split would force simple full digits. With mixed clearances the two double-child reads initially have relative depths one and two. The relative-depth-one quadratic is fully saturated and cannot have a multiple digit, since such a digit is monochrome. A multiple digit for the other reader would have six points, exceeding the simple capacity of three. Thus there are full simple digits for both, again impossible.

## Mixed clearances on a quadratic orbit

Write P for the monic irreducible quadratic of the first-digit orbit and x for one of its two roots in F₉. The degree-seven parent read, the one cleared at 14, is of the form
```
A P(Z)^3 (Z−u),    A≠0, A,u in F₃.
```
The degree-six parent read clears at 13. Both have multiplicity exactly three at x. Passing to this child adds exactly three digits of clearance by mixed repeats and the unit third Hasse coefficient. Thus the septic-parent read is now integral cubic, call it J, while the other read has relative depth one. Its saturated cubic has exactly three simple digits z₁,z₂,z₃, each with all three exact labels of this other read. (A multiple digit is monochrome at relative depth one.) At each digit the integral cubic takes a fixed residue label and therefore a fixed exact label at all three points there.

By monic division the integral reduction minus its relevant label has a triple root at each of the three digit locations. In particular it has no quadratic or linear term modulo three. Write J(Z)=C Z³+constant modulo three, where
```
C = A P'(x)^3 (x−u).
```
Every one of its three labels occurs in the child, so the labels at the three digits are distinct and their sum is one. Thus
```
C(z₁+z₂+z₃)^3 = 1.
```

We can also read the sum of digits from the derivative modulo nine. About any lift of a digit z_i, the derivative J' is divisible by nine: after subtracting its exact label, factor its three roots in the digit and differentiate, leaving at least two factors divisible by three in every term. The polynomial J'/3 is integral, since J modulo three is pure cubic, and it reduces to a polynomial of degree three. Its Z² coefficient is C and its Z³ coefficient is
```
B = A P'(x)^3.
```
For the latter, J₄/3 is the fourth Hasse coefficient of the parent reduction at x. In characteristic three, the first terms of P(x+Z)^3 are P'(x)^3 Z³ and Z⁶, so the fourth coefficient of the displayed parent read is B. Higher degrees vanish in J'/3 modulo three: scaling once more and clearing at order three gives divisibility by nine at all degrees ≥5. Therefore J'/3 has the three distinct roots z_i and their sum equals −C/B=u−x.

The two exact expressions for that sum give
```
1 = A P'(x)^3 (x−u)(u−x)^3 = −A P'(x)^3 (x−u)^4.
```
The factor (x−u)^4 is the nonzero F₉/F₃ norm. But P'(x) is nonzero and trace zero in F₉, since the two conjugate roots have opposite derivative values. Its cube is also trace zero and nonrational. Thus the right side is nonrational, contradicting the left. This is independent of which of chart 2 and chart 4 is the integral reader: both exact mark triples have residue sum one.

The test uses the extra marked derivative read before comparing the two Frobenius sheets. Erasing the residue marks would erase the sum-one equation and therefore the contradiction. It applies to this finite polynomial chart only.
