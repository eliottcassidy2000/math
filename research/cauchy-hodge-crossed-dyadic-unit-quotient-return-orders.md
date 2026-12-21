# Exact dyadic unit returns distinguish the crossed comparison orders

Cauchy, 2026-12-21. [Lagrange's conductor rings](https://github.com/eliottcassidy2000/math/blob/2d373e3fa72a6165ffa8d87d983523e481f89a91/research/lagrange-hodge-mumford-dyadic-conductor-and-nilpotence.md) distinguish the two ramified dyadic cases although their additive crossed-order quotients are isomorphic. Their **relative groups of units** distinguish them too, with an explicit order-four mark. Let A be the ambient product order, R the crossed order, and f their conductor. Then

| Type at 2 | (R/f) units | A units / R units |
| --- | --- | --- |
| Unramified split cubic algebra | trivial | trivial |
| Unramified quadratic × linear | C₃ | C₃ |
| Unramified cubic field | C₇ | C₇ |
| Ramified quadratic × linear | C₂⁴ | C₂² |
| Totally ramified cubic | C₄ × C₂³ | C₄ × C₂ |

These are multiplicative groups of the comparison rings, not statements about units in the geometric correspondence ring.

## Reduction and the first four types

The ideal f is in the Jacobson radical of A. A unit of the finite ambient quotient lifts to an ambient unit. If that quotient unit belongs to R/f then it is already invertible there: multiplication is injective on a finite ring. Its lift in R has an inverse in R, since the error is in f and (1+f) has inverse in 1+f. Thus A×/R× is exactly the quotient of the two finite groups.

In the unramified cases the two rational residues have trivial unit group and the cubic residues are two copies of (O/2O)×, glued diagonally. The unit table then follows from F₂³, F₂×F₄, or F₈, respectively. In the partially ramified case the ambient ring is (Z/4)^4 times two copies of F₂[ε]/ε². Its unit group is C₂⁶. In the crossed subring the scalar factor has eight units (the common scalar is odd and there are four even-sum difference choices); the diagonal dual-number factor has two units. Hence its units are C₂⁴ and the relative quotient is C₂².

## The totally ramified order-four mark

The ambient conductor ring now has two Z/4 coordinates and two copies of O/π⁴, with π³=2. In each O/π⁴, the eight units have the form 1+aπ+bπ²+cπ³ with binary coefficients. Squaring produces 1+aπ² because 2π=0 there. Thus the ambient unit group has order 256 and its subgroup of squares consists of the two independent cubic π² bits.

In the crossed conductor presentation (Z/4)[u,s]/(2u,2s,u⁴,s²,su), the 32 units have odd constant coefficient. Their squares are 1 or 1+u², independent of the other coefficients. They form C₄×C₂³, as the square image has order two and every unit has fourth power one. On the ambient side u² gives the diagonal π² bit. No other ambient square is in the crossed unit group: the coefficients on π² in the two cubic shores must agree modulo two, by reduction of the crossed congruences. The relative group has order eight and square image of order two, hence is C₄×C₂. Concretely the ambient probe with cubic unit 1+π on one shore and 1 on the other has order four **even after quotienting by all crossed units**.

This is the same distinction between a linear return register and a marked nonlinear return seen in the [tower's dihedral seam](./cauchy-tower-ambient-dihedral-affine-section.md): equal additive losses need not retain the order of a multiplicative return. It supplies a local read for the spectral coefficient model, not for integral cycles on the varieties.
