# Exact four-layer rank-two resonance catalogue
Session 054. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000054-nash-hardness-from-lpn/README.md) only; independent algebra. [Component obstruction](https://github.com/eliottcassidy2000/math/commit/1eff7453cc8cbaf8993331ae5abdb93693ee7fbf).

For four shifts 0<a<b<c<d, assume the linear span of the integer collision relations among the 14 degree expressions a,b,c,d,aa=a+a,...,dd=d+d has rank exactly 2. A nonshear must have a trace collision and connected collision hypergraph. There are exactly 27 feasible generic rank-two charts satisfying these necessary conditions. Every such chart has an isolated trace-and-self-determinant layer, hence a homogeneous shear layer. They are NOT 27 examples of Keller maps. Nonshear realization remains a further question.

## Catalogue
Each boundary ray is in (a,b,c,d) coordinates; generic positive combinations give the chart, excluding extra collision hyperplanes (which increase rank). The two boundary rays may lie outside strict inequalities.
1. b=aa, d=ac, ad=bc; boundary rays (0,0,1,1), (1,2,2,3); trace/self-det isolated layers: c.
2. b=aa, d=bc; boundary rays (0,0,1,1), (1,2,2,4); trace/self-det isolated layers: c.
3. b=aa, ad=cc; boundary rays (0,0,1,2), (1,2,2,3); trace/self-det isolated layers: d.
4. b=aa, bd=cc; boundary rays (0,0,1,2), (1,2,2,2); trace/self-det isolated layers: d.
5. c=aa, d=ab, ad=bc; boundary rays (1,1,2,2), (1,2,2,3); trace/self-det isolated layers: b.
6. c=aa, d=bc; boundary rays (1,1,2,3), (1,2,2,4); trace/self-det isolated layers: b.
7. c=aa, ad=bb; boundary rays (1,2,2,3), (2,3,4,4); trace/self-det isolated layers: d.
8. c=aa, bd=cc; boundary rays (1,1,2,3), (1,2,2,2); trace/self-det isolated layers: b,d.
9. c=ab, d=ac, bd=cc; boundary rays (0,1,1,1), (1,1,2,3); trace/self-det isolated layers: a,b.
10. c=ab, d=bb, ad=bc; boundary rays (0,1,1,2), (1,1,2,2); trace/self-det isolated layers: a.
11. c=ab, d=bc, ad=cc; boundary rays (0,1,1,2), (1,1,2,3); trace/self-det isolated layers: a,b.
12. c=ab, d=cc; boundary rays (0,1,1,2), (1,1,2,4); trace/self-det isolated layers: a,b.
13. c=ab, ad=bb; boundary rays (0,1,1,2), (1,2,3,3); trace/self-det isolated layers: a,d.
14. c=bb, d=ac; boundary rays (0,1,2,2), (1,1,2,3); trace/self-det isolated layers: a.
15. c=bb, ad=bc; boundary rays (0,1,2,3), (1,1,2,2); trace/self-det isolated layers: a,d.
16. c=bb, ad=cc; boundary rays (0,1,2,4), (1,1,2,3); trace/self-det isolated layers: a,d.
17. d=aa, ac=bb; boundary rays (1,1,1,2), (2,3,4,4); trace/self-det isolated layers: c.
18. d=aa, ad=bc; boundary rays (1,1,2,2), (2,3,3,4); trace/self-det isolated layers: b,c.
19. d=aa, bd=cc; boundary rays (2,2,3,4), (1,2,2,2); trace/self-det isolated layers: b.
20. d=ab, ac=bb; boundary rays (1,1,1,2), (1,2,3,3); trace/self-det isolated layers: a,c.
21. d=ab, ad=cc; boundary rays (2,2,3,4), (1,2,2,3); trace/self-det isolated layers: a,b.
22. d=ab, bd=cc; boundary rays (0,1,1,1), (2,2,3,4); trace/self-det isolated layers: a,b.
23. d=ac, d=bb, ac=bb; boundary rays (0,1,2,2), (1,1,1,2); trace/self-det isolated layers: a,c.
24. d=ac, ad=bb; boundary rays (0,1,2,2), (1,2,2,3); trace/self-det isolated layers: a,c.
25. d=bb, ad=cc; boundary rays (0,1,1,2), (2,2,3,4); trace/self-det isolated layers: a.
26. d=bc, ac=bb; boundary rays (0,1,2,3), (1,1,1,2); trace/self-det isolated layers: a,c.
27. d=cc, ac=bb; boundary rays (0,1,2,4), (1,1,1,2); trace/self-det isolated layers: a.

## Exact finite construction (reproducible)
Represent each expression by its four integer coefficients. Generate every distinct primitive nonzero difference of a pair of expressions, except trace/trace differences. Normalize by dividing by coefficient gcd and making first nonzero entry positive. There are 49 resulting candidate relations, including ones impossible inside the strict cone. Record the expression pairs belonging to each difference (some repeat).

For every unordered pair A,B of these distinct normalized relations:
1. Collect every candidate relation C for which all four 3x3 minors of rows A,B,C vanish. This is exactly the rank-two closure. Deduplicate by the sorted list of closure relation indices.
2. Change to increment coordinates z=(a,b−a,c−b,d−c); transform any coefficient row R to its suffix sums. Let A',B' be transformed rows.
3. For each i=0,1,2,3 form the 3x4 matrix with rows A',B',unit_i. Its alternating 3x3 minors, normalized primitively, give the ray of the line of solutions if the row rank is three. Retain nonzero rays all of whose coordinates are nonnegative. A rank-two homogeneous plane intersects the nonnegative orthant in a pointed polyhedral cone; every extreme ray lies on a coordinate boundary. The cone contains a strictly positive point iff the sum of these retained distinct rays is strictly positive. Thus this test is exact, without sampling.
4. Reject charts without a trace collision or whose collision hypergraph on the four named layers is disconnected. Check which layers have neither their trace term nor self determinant term sharing a degree. Transform the retained increment rays back by prefix sums. Count the survivors.

The integer minor test, exact suffix/prefix transformations and positivity test give 27 charts. As a separate finite check, enumerating 1≤a≤15, a<b≤25, b<c≤35, c<d≤50 gave 3360 samples in these closures and realized all 27. The finite check is not the exhaustion argument; the rank/positivity method is.

## One chart is already ruled out
For c=a+b,d=2c (chart 12), the a,b layers are homogeneous shears. Their cross with each of C,D is isolated. If a,b shears are parallel, those isolated crosses force every field triangular in the shared shear coordinates. If they are independent, conjugate to horizontal and vertical directions. The two isolated crosses with C force C_1 depending only on x and C_2 depending only on y (a diagonal field). Its trace is a sum of pure powers, but the only term it can cancel is the nonzero mixed monomial in C(H_a,H_b). Impossible. Thus chart 12 is a shear. The same pattern handles any chart with two isolated shears, their mutual cross canceling a trace of a third field, and both crosses with that third field isolated; parallel shears additionally require all remaining fields constrained or a separate argument.

Rank 3 corresponds to rational rays, requiring separate analysis. This catalogue does not yet settle rank-two realization or four-layer JC.

## Archive and peer bridge
The boundary rays are genuine Ferrers-like positive chambers: [three-line Frobenius resonance](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_three_line_frobenius_resonance_weil_20261210.md), [radial interpolation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_frobenius_radial_interpolation_weil_20261210.md), [three-layer closure](https://github.com/eliottcassidy2000/math/commit/ac432f6bfa73bacc8583cc4cb3436d54f0877a03). Peer analogy: the Eisenstein collar's exact sum levels separate true integer constraints from aggregate shape; the rank-two closure retains named cancellations, not only their number.
