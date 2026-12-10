# Rational rotations attain the first unpaired cubic boundaries

December 10, 2026. The [odd maximal-rank theorem](pollock_odd_maximal_affine_power_pairing_fermat_20261210.md) excludes unpaired rational cancellation at 2d+1 cubic slots. Here the very next slot suffices for every rank d≥2. Moreover the fully live, distinct-direction threshold at rank three is attained by eight unweighted integer forms, not just by a weighted relation on a conic. This answers two concrete existence questions about affine cubic cancellation, not the pointwise Pollock conjectures.

## Six forms and two variables

Take a rational Pythagorean rotation (r,s) with r²+s²=1. Put
    A=r x−s y, B=s x+r y, U=A+B, V=A−B.
Then U²+V²=2x²+2y². The six forms
    y+U, y−U, y+V, y−V, −2y+x, −2y−x
have zero sum and zero sum of cubes. Indeed their sum of cubes is
    2y³+6yU² +2y³+6yV² −16y³−12yx²
    =6y(U²+V²−2x²−2y²)=0.
At (r,s)=(5/13,12/13), multiply the forms by 13 to get the explicit certificate
    17x+6y, −17x+20y, −7x−4y, 7x+30y, 13x−26y, −13x−26y.
All six projective directions are distinct (their slopes are distinct), so no opposite pair was hidden in the construction. The cubic coefficients can also be checked directly by the four sums of a^(3−j)b^j for j=0,1,2,3, all zero. An open set of real rotations near this one retains distinct directions and admits dense rational rotations, hence there are infinitely many such rational packets.

Appending d−2 independent opposite pairs gives an unpaired rank-d cancellation with 2d+2 slots. With the odd rigidity theorem this is the exact first possible slot count, over Q, for any unpaired rank d≥2. The padding pairs do cancel separately: the statement only claims one live non-paired block of rank two in general rank, not that the entire rank-d relation is live.

## Eight fully live directions at rank three

Write U=rx+sz and V=−sx+rz for another rational rotation. Use the eight forms
    y+x, y−x, y+z, y−z, −y+U, −y−U, −y+V, −y−V.
Their sum is zero. The first four cubes sum to 4y³+6y(x²+z²) and the latter four to −4y³−6y(U²+V²); the rotation forces cancellation. For instance r=3/5 and s=4/5 gives integers after multiplying by 5. After normalizing the coefficient of y to 1, all eight lie on the smooth conic X²+Z²=Y² in the plane of coefficient directions. The first four are axial points and the second four are a non-axial rotated copy, giving eight distinct directions and rank three.

There is no weighted dependency among a proper subset of these eight cubic directions: the rational parametrization of that conic pulls plane cubics back to all binary forms of degree six (the degree-two Veronese substitutions span every monomial), and evaluation on at most seven distinct parameters is independent. Hence the eight-term dependency is fully live, indecomposable and unique up to scale. It attains [Euler's eight-direction lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796910074582749) with rational cubes as coefficients, and realizes the smooth-conic case of [Kaczynski's classification](https://github.com/eliottcassidy2000/math/commit/265d6831819b9661b0283d7c8d3768d66dbf304d).

## Resulting tetrahedral sums

Let T(n)=n(n+1)(n+2)/6. For forms L_i in either packet and an integer center C making all shifted input indices nonnegative, expansion gives
    Σ_i T(C+L_i) = n_slots T(C) + (C+1)/2 · Σ_i L_i²,
since both the linear and cubic sums are zero. Before denominator clearing the six-term sum of squares is 6x²+16y²; the eight-term sum is 4(x²+z²+2y²). After multiplying the forms by a common denominator multiply the squared terms by its square. Thus the new leading geometry is genuinely unpaired, but it still yields positive restricted quadratic families. It does not remove the height or coverage problem for five tetrahedral terms.
