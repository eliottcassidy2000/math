# 25±3, the rational 29-cycle, and three ways of lifting 105 to 210

## The old small clocks, with their scope

The repo's [first lonely time study](../../hypotheses/HYP-9210-latest-first-lonely-time.md) proves the two- and three-speed maxima 4/9 and 7/16. It records 11/25 as the four-speed finite record, not a universal upper bound. For the explicit speed set (1,3,4,5) with 1/5 separation, intersect the four interval constraints on 0<t≤1/2. Speed 1 forces t≥1/5; speeds 3 and 5 leave [6/25,4/15] or [11/25,1/2]; speed 4 eliminates the first and cuts the second at 9/20. Reflecting gives exactly [11/25,9/20]∪[11/20,14/25] in one period. The outside endpoints are literally (25−3)/50 and (25+3)/50; the middle is a gap, not a filled interval.

The [rational 29/16 cycle audit](../../../01-canon/theorems/THM-4139-rational-three-cycle-order-six-lift-and-horizontal-carrier.md) has the three-cycle −7/4→5/4→−1/4→−7/4 for f(x)=x²−29/16. Its equal spacing is 3/2. Thus 9/4 is the square of the spacing, 4/9 is its reciprocal, and 29/16+7/16=9/4 exactly. The multiplier of f³ is instead 35/8. The nearby lonely-time values do not provide a conjugacy between the two dynamical systems. For prior arithmetic minimality of the denominator see [Morton and Raianu](https://www.sciencedirect.com/science/article/abs/pii/S0022314X22000257).

## Why 29 is more than a shared integer

Let Q be the Fibonacci matrix. Its odd-index Cayley–Hamilton comparison is Q^(2k)−I=L_k Q^k. At k=7, L_7=29, so Q^14≡I mod 29; the two eigenvalues mod 29 are 6 and 24, with orders 14 and 7. This gives Π(29)=14. At k=9, L_9=76, recovering the earlier period 18 and its three moduli 19,38,76. The repo's [Pell construction](../golden_105_210_pell_packing_20261204/README.md) identifies this same 29 as 2·14+1, the hypotenuse of (20,21,29), with area T_20=210=2T_14.

At p=29 the quadratic f reduces to squaring. The rational 3-cycle becomes 20→23→7→20. These are in the order-seven subgroup of F_29^×. The inverse orbit is 16→24→25→16, so it contains the Fibonacci eigenvalue 24 itself. In exponent coordinates based at generator 24, squaring is j↦2j and a Fibonacci step on its eigenline is j↦j+1. They do not commute: SA=A²S, and generate C7⋊C3, the affine automorphism group of Paley 7. This group has 21 elements but no element of order 21: nonidentity multiplier elements have cube one, and a nonidentity translation has order seven. That is an explicit obstruction to replacing two independent clocks by one clock on the same seven labels. It says nothing about the absence of a 21-path tournament.

On separate registers, the product return time is the lcm. With the three-cycle and the marked golden quintic's order-five translation, the two Fibonacci eigenlines give returns lcm(7,3,5)=105 and lcm(14,3,5)=210. The order-five phase here is a separate register, not Frobenius at 29. A second, independent identity uses the real three-cycle multiplier: (35/8)·(3/2)=105/16, factoring the numerator into its cycle factors 5·7 and its odd Collatz factor 3. This identity is on multipliers, not a dynamical semiconjugacy.

## Doubling the actual modulus is a different lift

The [105 atlas](../105_research_atlas_20261018f.md) and its [primitive golden fibres](../denominator_fibre_recursion_20261004.md) give 96 primitive cycles of length 16 and 96 of length 80 mod 105. CRT for modulus 210 takes the direct product with Q on F₂², whose state set is one fixed origin and one 3-cycle of nonzero vectors. Each 105-cycle of length ell therefore lifts to one ell-cycle and one 3ell-cycle; all ell divide 80. Primitivity mod 210 discards the first lift. Thus the primitive table becomes 96 cycles of length 48 and 96 of length 240. A direct orbit census verified both tables. Π(210)=240, not twice 80, although the modulus doubles. This is distinct from the independent 105/210 time register above.

## The Euler-product meaning of the logs and of 4/9

[NIST DLMF](https://dlmf.nist.gov/27.4) and the [Basel value](https://dlmf.nist.gov/25.6) give
    ζ(2)=π²/6=∏_p (1−p⁻²)⁻¹,
    log ζ(2)=Σ_p Σ_{k≥1} 1/(k p^(2k)),
    −ζ′(2)/ζ(2)=Σ_p log p/(p²−1).
The product makes coprime density global; the logarithm separates its prime factors; the derivative replaces a prime-power weight by its additive size contribution. For the limiting gcd G of a uniformly sampled lattice pair, the exponents are independent with Pr(v_p(G)=j)=(1−p⁻²)p^(−2j). Thus E[log G]=−ζ′(2)/ζ(2), and the user's previous 18 log n/(π²n²) is exactly the mass of n in three times the log-weighted gcd measure.

For a finite wheel the primitive fraction is ∏_{p|m}(1−p⁻²). At m=105 this counts 9216 primitive pairs; adding p=2 multiplies their fraction by 3/4 but their number by 3 (27648), precisely the orbit lift above. In the additive logarithmic cost it adds log(2)/3, the mean contribution of the 2-adic gcd exponent. Sieving at both 2 and 3 gives (3/4)(8/9)=2/3 for one pair; doing so for two independent pairs gives exactly 4/9. This 4/9, the reciprocal square of the 3/2 spacing, and the first lonely time at two speeds are separate constructions with the same value.
