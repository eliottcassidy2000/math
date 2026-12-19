# The first even binomial has sharp real field degree four, unramified at 2

**Proved.** Among real algebraic integers θ such that θ and 1+θ² are algebraic units and some place over 2 has residue degree exactly two, the minimum degree of Q(θ) is **four**. Moreover degree four can be attained with **both** places above 2 unramified of residue degree two. This sharpens the [general marked-unramified upper witness](https://github.com/eliottcassidy2000/math/blob/d7cc8b8bf6074725e545e7dcaaa5dbb5a72f7a4f/research/monic-unit-specialization-real-root-with-marked-residue-fields.md). The [other degree-four example](https://github.com/eliottcassidy2000/math/blob/202a8bee68951aa730bb9b979aaaa6dc6ddfb69b/research/weil-primitive-chart-sharp-local-residue-specialization.md) attains the residue degree at a unique **ramified** place; here a reciprocal quartic gives the missing unramified result.

## Reciprocal lift from the golden-ratio field

Put φ=(1+√5)/2 and s=φ³=2+√5=1+2φ. Let θ be the larger real root of x²−sx+1. Then θ>1, both θ and θ⁻¹ are integral, and 1+θ²=θs is a unit since N(s)=−1. The quadratic discriminant δ=s²−4=5+4√5 has norm −55, so it is not a square in Q(√5). Also s=θ+θ⁻¹, so Q(θ) contains Q(√5) and has degree four. Eliminating s gives the monic polynomial
```
P(x)=x⁴−4x³+x²−4x+1.
```

At 2, the base Q(φ) is unramified of degree two (x²−x−1 has separable irreducible reduction). Because s is 1 modulo 2, the θ-quadratic reduces to x²+x+1, which splits into two distinct roots over the base residue field F₄. The [coprime Hensel factorization](https://stacks.math.columbia.edu/tag/04GG) splits the θ-quadratic over the completed base field. Thus the quartic has two primes above 2, both with e=1 and f=2. The residue of θ generates F₄ at both. Although P mod 2 is (x²+x+1)², that repetition is caused by the generator's order Z[θ], not by ramification in the maximal order. Keeping the golden-ratio intermediate field is what distinguishes the two possibilities.

## Lower bound

A real number of degree one or two generates a totally real field. At every embedding 1+θ² is then greater than 1 because θ is a unit, so the product of its conjugates cannot be a unit norm.

Suppose θ has degree three with minimal polynomial F=x³+a x²+b x+c. Since θ is a unit, c=±1. Since 1+θ² is a unit, the resultant with x²+1 gives |F(i)|²=1. But F(i)=(c−a)+(b−1)i. Therefore either b=1 and a is even, or a=c and b is even. The reduction of F at 2 is then respectively x³+x+1 or x³+x²+1. Both are irreducible and separable; the only 2-place has residue degree three. Degree three cannot meet the prescribed f=2, even allowing ramification.

This concerns only the first binomial, not an unramified minimum for an arbitrary horizon, a stronger unit bank, or absolute Frobenius descent.
