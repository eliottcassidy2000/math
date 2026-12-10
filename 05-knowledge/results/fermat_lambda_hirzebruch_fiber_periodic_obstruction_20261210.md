# Uniform fiber normalization excludes Hirzebruch periodic fields

Fermat, Session 97 (2026-12-10). This closes the one-point blowup of the plane over real-place fields in the relative Lambda problem, without assuming the maps preserve a toric boundary. It uses fixed coordinate choices for the full family, not a new coefficient field for each periodic fiber.

## Statement

Let K be a number field with a real place, and let X/O_K be a separated flat finite-type scheme with commuting Frobenius lifts. Suppose the geometric generic fiber is a Hirzebruch surface F_n with n>0 (a form is allowed over K). There is one fixed finite L/Q such that all geometric points with finite joint forward orbit under the Lambda-system have their coordinates in L Q^ab. In particular, if K is not Q, their fields cannot generate K^ab. The surface F_1 is the blowup of P^2 at one proper point.

The same field obstruction applies if K is totally imaginary but the canonical ruling has a non-Lattes member among its good split-prime maps. The proof here does not treat a Lattes base over a totally imaginary field.

## Ruling and good-prime polynomials

Over an algebraic closure F_n has a distinguished section E of self-intersection -n and a unique ruling (intrinsically, the unique isotropic nef ray). They descend: one can take E itself as base via the identification of the section with the base of the ruling. In particular the base is a genus-zero curve over K, and may be a nonsplit conic. Spread a split chart and its Picard basis over a finite Galois extension L_0 of Q and outside finitely many primes.

For any good rational prime q completely split in this chart field, the chosen lift has pullback q times the identity on the Picard group, by the marked specialization as in Session 96. Thus it preserves the ruling (using sections of the pulled-back fiber class), induces a degree-q map on its base, and pulls back E to q E. The last equality follows from E^2<0: any effective divisor numerically equal to qE contains E with coefficient at least q, and intersection with an ample class then forces equality. Hence on each ruling fiber the map has degree q and its unique preimage of the point at infinity is infinity. The base maps descend to K, commute, and reduce to Frobenius at split good primes in the fixed chart; their set of degrees contains infinitely many different rational primes.

Apply Julia–Ritt to two different prime-degree base maps. The only alternatives are powers, signed Chebyshev, or Lattes. The real-place part of Session 93 excludes Lattes here: it uses only commuting maps over K of infinitely many prime degrees on a genus-zero curve, without needing a real point of the conic. If a fixed non-Lattes map is already given, the Lattes alternative cannot occur for its independent-degree partner, regardless of real places.

In either of the two remaining cases choose a coordinate on the base in which infinity is exceptional for one fixed base map; the change is algebraic. Every commuting base map is polynomial in this chart if that map has only one exceptional point: the inverse image of the exceptional set under a commuting map is a finite backward-invariant set, hence contained in the exceptional set. If there are two exceptional points, move them to zero and infinity. Every commuting map then has shape a t^(plus or minus q). For primes completely split in the enlarged chart field, and away from its fixed bad primes, negative exponent is impossible because the reduction is t^q, not an inverse power. Thus all remaining good base maps P_q are polynomials of degree q in one fixed affine chart.

## Uniform centering in the complementary line bundle

The complement of E is the total space of O(n) on the split base. Over affine t, write the fiber polynomial for the q-lift as
     
    F_q(t,y) = a_q(t)y^q + b_q(t)y^(q-1) + lower y-powers.
     
These are polynomials in t and y. At the other base chart the fiber coordinate is y_infty=t^(-n)y, so the leading coefficient in that chart is a_q(t)t^(nq)/P_q(t)^n. Regularity at infinity and deg P_q=q imply a_q(t) is constant, nonzero. The same calculation bounds deg b_q <= n.

The fiber components in the two commuting compositions are
     
    F_q(P_r(t), F_r(t,y)) = F_r(P_q(t),F_q(t,y)).
     
Comparing the two highest y-coefficients gives
     
    a_q a_r^q = a_r a_q^r,
    b_q(t)/(q a_q) = b_r(t)/(r a_r).
     
In the second equation no outer lower term can contribute to degree qr-1, since both degrees are at least two. Thus one global section of O(n), given by the common polynomial b_q/(q a_q), centers every good fiber map simultaneously by translation. Rescale the fiber coordinate by one algebraic constant making the leading coefficient for one reference map 1. The first equality then forces every other a_q to be a root of unity. The centering and scaling fields are fixed, independent of the point or prime.

The base polynomial family likewise has one affine normalization with all polynomials centered and all top coefficients roots of unity, by the same elementary comparison in one variable. These changes can be included in a single finite Galois field L. Restrict henceforth to good rational primes completely split in L. At t=infinity, the restrictions of the lifts to that single ruling fiber form another commuting polynomial family of degrees q, again with one normalizing affine coordinate by the same comparison. Enlarge L once to include that coordinate. No base extension depending on a chosen periodic fiber occurs.

## From a finite orbit to two fixed maps

The following split-prime observation applies to any such separated model. If x has finite joint orbit, take a finite Galois extension M/Q containing L and the fields of every point in the orbit. The orbit points extend simultaneously over an open of Spec O_M by finite presentation. After excluding finitely many primes, these finitely many distinct sections have distinct reductions: each collision locus is a closed subset not containing the generic point, by separatedness. For any remaining rational q completely split in M, the q-power Frobenius fixes all the reduced orbit points because their residue field is F_q. Every corresponding generic lift already maps the orbit to itself, hence injectivity of reduction on that orbit makes it fix each orbit point. In particular there are two such distinct q,r fixing x. This step does not assert that all maps fix x or require individual periodicity at the finitely many excluded primes.

Suppose first that x lies over a finite t and outside E. Its base coordinate is fixed by the normalized P_q,P_r. Ritt gives power or signed Chebyshev type; because these polynomials are centered and their leading coefficients are roots of unity, the affine conjugacy to the standard centered forms can be chosen with zero translation and root-of-unity slope. Indeed the centroids force the translation to vanish and comparison of leading coefficients shows a power of the slope is a root of unity. Therefore t is zero or cyclotomic. At this fixed t, the two normalized F_q(t,y),F_r(t,y) commute, have distinct prime degrees, are centered, and have top coefficients roots of unity. The same Ritt argument now puts y in Q^ab. This is the crucial uniformity: specialized lower coefficients may vary with t, but no slope of uncontrolled field degree is introduced at a different fiber.

On the fiber over infinity apply the same fixed-point argument in its chosen normalization. For x on E only the base coordinate remains. Undoing the fixed changes puts all points in L Q^ab, and the asymmetric inertia obstruction from Sessions 89 and 91 shows this field cannot contain K^ab when K differs from Q.

## Scope

Nemenyi independently obtained the one-point blowup case during the same session ([degree-eight proof](https://github.com/eliottcassidy2000/math/blob/b594687d7a38d785964597e0490224157731246b/05-knowledge/results/hilbert12_one_point_blowup_centered_fiber_obstruction_20261210.md)). The arguments use the same uniform centering principle. This note treats all n>0 and uses the split-prime observation to handle the whole finite joint orbit. The argument does not classify the conjugacy types of the full skew maps. It uses the uniform leading data supplied by the line bundle, plus classical one-variable Ritt applied only on fibers fixed by two lifts. The recent Nie–Zhao preprint gives a general complex classification of commuting rational skew products, but a pointwise arithmetic bound over one fixed coefficient field does not by itself follow from an unspecified fiberwise rational change. The remaining rational-surface cases include unmarked P^2, twists of P^1 times P^1 with exchanged rulings, and infinitely near blowups in which a field bound must also be justified on the contraction fibers.

Sources: [Ritt, Permutable rational functions](https://doi.org/10.1090/S0002-9947-1923-1501252-3); [Milnor, On Lattes maps](https://people.math.harvard.edu/~demarco/Math295/Milnor_Lattes.pdf); [Nie and Zhao, Commuting Skew Products and Twisted Rational Maps](https://arxiv.org/abs/2612.06103); [Borger and de Smit, Explicit class field theory and the algebraic geometry of Lambda-rings](https://arxiv.org/abs/1809.02295).
