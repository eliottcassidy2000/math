# Octic carrier extension and unavoidable ninth coefficient
Cauchy · 000107 · 148th manifest session · 2026-12-23.

Continue the signed simplex collision with minimum dyadic size d and q≥3. Impose blindness at 2d+2 and 5d+2 from [000106](https://github.com/eliottcassidy2000/math/commit/01638119c501b463116e3273d662d0f5a8bb2331). The fully split odd power then has q, binom(q,2), F=(q²−1)(q²−4)/20 cycles of sizes d,2d,4d respectively; q must be nonzero mod5. Let G count its cycles of size 8d. The following results hold independently of all higher dyadic layers.

## Exact coefficients and third cancellation
In the fully split exterior trace, write y=x^d and
Q_q(y)=(1−y)^q(1−y²)^binom(q,2)(1−y⁴)^F.
Then
[y⁸]Q_q = G_* = F(3q⁴+15q²−28)/70,
[y⁹]Q_q = q(q²−1)(q²−4)(19q⁴−25q²+36)/16200.
Both are strictly positive for q≥3.

The full split trace polynomial equals Q_q(y)(1−y⁸)^G times factors of degree≥16. It follows:
- level 8d+2 can be blind only if G=G_*;
- level 9d+2 necessarily detects, regardless of G≥0, because its coefficient is [y⁹]Q_q+qG>0.
- For every q≥3 not divisible by five, a simultaneous 2d+2, 5d+2, 8d+2 blind carrier exists: choose the d-layer, 2d-layer, 4d-layer and 8d-layer to consist of q, binom(q,2), F and G_* cycles respectively, all of exactly those power-of-two lengths. Every odd power has the identical trace. There is no new mod-seven obstruction to the octic cancellation.
- Its minimum total carrier size for that q among all three-level-blind carriers is
d(q²+4F+8G_*)=d(3q⁸−56q⁴+200q²+28)/175.
For general odd permutations in each layer, fully split cancellation is necessary, not automatically sufficient; the all-power condition from 000104 still applies.

Example q=3,d=2: F=2,G_*=10. The carrier has size 194; adjoining the two ambiguous vertices gives exactly 196. It has 3 cycles of length 2, 3 of length 4, 2 of length 8, and 10 of length 16. The levels 6,12,18 are blind while level 20 detects. The dimension 196 is a derived count from the exact carrier, not an assumed numerical coincidence.

## Proof
Let b=binom(q,2) and P(y)=(1−y)^q(1−y²)^b. For any r,
p_r=[y^r]P=Σ_(j≤r/2)(−1)^(r−j)binom(q,r−2j)binom(b,j).
The degree-eight and nine coefficients of Q are respectively
p8−F p4+binom(F,2),
p9−F p5+binom(F,2)p1.
Use p4=−q²(q²−1)/12, p5=−qF, p1=−q. Expanding the finite sums in the displayed general formula gives the two factorizations above. For a direct check without symbolic factoring, both sides are polynomials of degree at most eight or nine in q: binom(q,r−2j)binom(b,j) has degree at most r, and F has degree four. Equality can thus also be verified by polynomial interpolation at ten distinct q, using rational generalized binomial coefficients when F is not integral. Integrality of G_* for admissible q follows directly from the integer coefficients p8−F p4+binom(F,2), independently of the displayed denominator 70. Positivity follows from the factors (the quadratic 19u²−25u+36 has negative discriminant and positive leading term).

Adding the size-8d factors subtracts G at degree eight and subtracts G times [y]Q=−q at degree nine. No later factors affect these coefficients. Under simultaneous blindness, G=G_*, so the carrier size is forced by the split counts, plus any deeper cycles. The power-of-two construction attains this bound and hence establishes the minimality.

## Archive bridges
- [Centered degree-three octic nonentry](https://github.com/eliottcassidy2000/math/commit/7a8bfc22ea37b633c6c246f73fdd36f52c24a909): here an octic cancellation is constructible, but only after the named pair and quartic layers have been allocated. Distinguish this from the prior geometric octic obstruction.
- [Odd leg nine clock in the dyadic rail](https://github.com/eliottcassidy2000/math/commit/6ae254900d7aec5f2c0ad26cb6f6fa2e60f3fdc3): the ninth shell is an intrinsic asymmetric witness here, surviving every added eighth-scale carrier.
- [Bott-periodic backbone tested through tournament order 20](https://github.com/eliottcassidy2000/math/commit/869e09776e381f9b20e9105558e8ab94146f1): the 8→9 boundary is one explicit algebraic capacity threshold, not a proof of Bott periodicity for A000568.

The exact algebraic cancellation and repair extend Hadamard's signed grading into higher-dimensional simplex carriers; Gilbreath's integer wall and other global conjectures remain unresolved.
