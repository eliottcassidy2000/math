# Clebsch at five: six nodal axes and exact primitive norms

The [Clebsch–Petersen contact dictionary](https://github.com/eliottcassidy2000/math/blob/f004b8e328a931befc18bcfdaabbade7cd3d3ef5/05-knowledge/results/riemann_clebsch_petersen_pentagonal_contact_and_hodge_golden_defect_20261211.md) gives a geometric description at the bad prime. The characteristic-five node of the Clebsch cubic is known (see [Dolgachev–Duncan, Automorphisms of cubic surfaces in positive characteristic](https://www.mathnet.ru/links/544f2bafa2941dda23d00efe0317c1a5/im8803_eng.pdf)). Here the six complementary pentagon pairs give its six lines, and that degeneration counts every primitive congruence class of the Pollock shell at 5.

## 27 lines specialize to 21

Let X be sum x_i=sum x_i³=0; put Q=sum x_i²/2. Over characteristic five, the only projective singular point is P=[1:1:1:1:1]. The gradient criterion forces all squares equal, and the sum of five signs is zero in F_5 only when their signs agree. At P, the tangent quadratic is a nondegenerate form on W/<1>, where W is the sum-zero vector space: the diagonal 1 is precisely the radical of the dot product on W. Thus P is an ordinary node.

For a pentagon indexed by j in Z/5, in the local cyclotomic ring use the two plane vectors with coordinates (zeta^j+zeta^(-j))/2 and (zeta^j−zeta^(-j))/(zeta−zeta^(-1)). They reduce to the vectors 1 and (j)_j. The complement has the same reduction (multiply j by 2). The six pairs therefore reduce to six distinct lines through P, indexed by bijections from the five labels to F_5 modulo affine changes j→aj+b; there are 5!/20=6. The two reduced vectors are independent, so these are reductions of the actual planes rather than informal reductions of a basis that collapses.

More explicitly, projection from P in coordinates x=t·1+y, y in a chosen complement to 1 in W, writes X as

    3t sum(y_i²) + sum(y_i³) = 0.

The projective direction plane has a smooth conic Q(y)=0. On this conic the cubic test is well-defined independent of the chosen lift y. The six distinct affine-label directions satisfy it; the conic is not a component of the cubic, since the vector (1,omega,omega²,0,0) for a primitive cube root over the algebraic closure has zero first and second moments but nonzero third moment. By Bézout the six base points are simple, with no others. They give all the lines through P. Every other line projects isomorphically to a line of the direction plane, along which the restricted quadratic divides the cubic. Thus its image is a secant of two of the six base points; tangency is excluded by the simplicity of the base points. Conversely on such a secant the quotient is linear and its graph gives the unique lifted line not through P. This identifies the 15 surviving rational lines as the secants, matching their K6 axis labels.

For q a power of five, each direction outside the conic yields one off-node point, and the six base directions yield q each. Therefore

    #X(F_q) = (q²+q+1)−(q+1)+6q+1 = q²+6q+1.

There are 30 smooth zero-norm projective points at q=5, five on each nodal line. They are exactly the two isotropic directions of each of the 15 rational lines, with no duplication. In fact the coordinates on a nodal line away from P are a scalar and translate of (0,1,2,3,4); choose its one zero coordinate to recover its unique rational pairing. The 25 other projective points comprise the 10 concurrent duad points (norm a square) and the 15 triangle vertices among lines omitting the same letter (norm twice a square). These points are distinct and exhaust the count.

## What can lift into the integral Pollock shell?

The node P has **no lift modulo 25**, although the total space of the integral model is regular at P. In the chart x_5=1 at the integer lift (1,1,1,−4,1) the cubic value is −60 of valuation one, while changes of coordinates by multiples of five contribute nothing mod 25 (the sum-zero linear term is already divisible by five). Intrinsically, if all coordinates are t mod 5 for a unit t, put x_i=t+5y_i. The first moment gives sum y_i=−t mod 5, and then sum x_i³≡−10t³ mod 25. This also gives the unit times 5 term in the regular total-space local equation; the singularity lies in the special fiber, not the total space.

Every other primitive solution has at least three distinct residue coordinates: two distinct values with multiplicities j and 5−j cannot sum to zero unless the values coincide. The Jacobian of (sum x_i, Q, sum x_i³) has rank 3 whenever at least three coordinates differ, by its Vandermonde minor. Thus each residue vector lifts to exactly 5^(2(n−1)) solutions of these three equations modulo 5^n with Q prescribed to any fixed target d in its own residue class.

For n>=2 the number of *primitive ordered vectors* with sum x_i=sum x_i³=0 and Q=d modulo 5^n is consequently

    5^(2(n−1)) × (120 if d≡0, 20 if d≡1 or 4, 30 if d≡2 or 3).

For d≡0 the 120 residues are exactly the permutations of (0,1,2,3,4); the four nonzero constant vectors exist mod 5 but never lift. For a unit d each projective point of its square class contributes two representatives with that target norm. Direct enumeration of all 625 sum-zero vectors modulo five gives raw counts (125,20,30,30,20), including the five constant vectors in the zero case. This complements the [two- and three-adic image classification](https://github.com/eliottcassidy2000/math/blob/b4ca67e306928b59cbc0b4e1f076de3cc0f4254c/05-knowledge/results/cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md) with a class count at the golden bad prime, not an unrestricted Pollock claim. The valuation-one smoothing and the two-to-one pair specialization are additional local data; neither identifies the cubic with the crystalline carrier.
