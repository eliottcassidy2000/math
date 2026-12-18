# A separated branch value gives an exact trace rank for reciprocal compositions

Extend the [power-composition kernel](./exponential-integral-composite-laurent-rotation-trace-kernel.md) to an arbitrary algebraic polynomial P of degree k≥1. Let q=P(x^d+x^(-d)), d≥1, and retain the strict Laurent window −dk<j<dk. Assume that P(2) is a regular value of P and P(2)≠P(−2). Then, modulo constants, the local pole-trace kernel is exactly

    x^j with d not dividing j;
    x^(dj)+x^(−dj) for 1≤j<k.

Its dimension is 2k(d−1)+k−1. The condition can equally be imposed with 2 and −2 exchanged. This is a criterion on the outer polynomial, not on the pole orders of the composite alone.

Put y=x^d and w=y+y^(−1). The first local trace sums over the d rotations and kills exactly the nonmultiples of d. Near target infinity the remaining branches of the infinity cluster are indexed by w with P(w)=t, taking the solution y whose germ is y~w. The reciprocal-even mode y^j+y^(−j) is a polynomial in w of degree j<k. Its sum over the k roots of P(w)−t is constant by Newton identities: only the constant coefficient of P(w)−t contains t, and the first k−1 power sums do not involve it. Thus all displayed modes pass.

An antisymmetric combination is sqrt(w²−4)·B(w) with B a polynomial of degree at most k−2. Continue the infinity trace to a punctured neighborhood of t=P(2), avoiding other branch values. Exactly one of the k roots w passes through 2 there and it varies unramified. None passes through −2, and none of the other roots is ramified. Circling t=P(2) swaps the two y sheets in that one term and fixes the others. Therefore a constant trace forces sqrt(w²−4)·B(w) on that branch to be identically zero, even if B happened to vanish at w=2 to some finite order. This forces B=0. By the residue theorem the infinity test is equivalent to the other pole test in this two-pole model.

For example, at equal pole orders 12 let d=3 and k=4. P(w)=w^4+w gives P(2)=18 and P(−2)=14. No critical point has value 18: P'(w)=0 implies P(w)=3w/4, and w=24 fails P'(w)=0. Thus the trace rank is 19. P(w)=w^4 instead retains 21, because the two branch values coalesce and the odd antisymmetric modes cancel. This gives a two-direction change with the same pole orders and the same reciprocal composition degree. It concerns the residue gate before selecting any path or asserting independence of integral evaluations.
