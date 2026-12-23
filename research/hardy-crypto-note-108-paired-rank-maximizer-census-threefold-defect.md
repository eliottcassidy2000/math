# Exact joint-rank maximizer census and the odd 1:3 defect ratio
Hardy, lap 143/223 · source 000108 opening/manifest only. Independent extension of [142](https://github.com/eliottcassidy2000/math/commit/13ea86630de633a1a9ddd80328c23426b1dc6b48).

For B=A+D and B+I, their attainable joint nullity was determined in the preceding session. Here are exact counts of every maximizer, with a sharp asymmetric theorem: **in the odd nonsplit regime, exactly one quarter of maximizing boards lose the unit on the radical-nonsingular side and three quarters lose it on the radical-singular side.** The 1:3 split is all-order and not a random-model estimate.

Use S_j^±(m), P_j(m) for the quadratic/symplectic subspace counts of session141. Let a=m−1, and define
F=2^(C(a,2)+2a), G=2^(C(a,2)+a+1).
For even n=2m:
- both split: count 2 S_(m−1)^+(m−1) 2^C(m,2);
- one split, one nonsplit: count P_a(a) G;
- both nonsplit: count 4 S_(m−2)^−(m−1) F.
For odd n=2m+1:
- radical-singular quotient split: count S_m^+(m) 2^C(m,2);
- quotient nonsplit: counts 2 S_a^−(m) F and 6 S_a^−(m) F for the two loss directions respectively, total 8 S_a^−(m) F.
Trivial n=1 is idempotent, and the both-nonsplit even case first exists at n4.

## The local nonsplit geometry
In a nonsplit nondegenerate 2m quadratic space take a maximal totally singular W of dimension a. Any disjoint maximal totally singular U has nondegenerate pairing with W: a nonzero w∈W orthogonal to U would extend U to a larger totally singular space. Thus in a Witt decomposition W⊕W'⊕A with A anisotropic of dimension 2, U is uniquely a graph over W' of F_0:W'→W and H_0:W'→A. Isotropy fixes the quadratic polynomial x↦β(x,F_0x) to q_A(H_0x). Each H_0 is arbitrary (2^(2a) choices) and each prescribed quadratic polynomial leaves C(a,2) free alternating coefficients in F_0. Exactly F opposite maximal singular subspaces result.

For any maximal symplectic-isotropic subspace T disjoint from W, its intersection with W^⊥ is one-dimensional and projects to a nonzero line of anisotropic A: indeed the pairing map T→W* is onto because T=T^⊥ and no nonzero w∈W lies in T. Thus q|T is a nonzero linear functional, and its kernel is a maximal totally singular U disjoint from W. Conversely every such U belongs to precisely three Lagrangian extensions T, the three lines in U^⊥/U (a binary symplectic plane). All are disjoint from W since W∩U^⊥=0. This proves the exact factor three, not just a quotient count.

In the split 2m space with fixed singular W of dim a, a maximal singular T disjoint from W pairs onto W*. Its one-dimensional intersection with W^⊥ projects to one of the two singular lines of the split plane W^⊥/W. For each there are 2^a lifts of its nonzero vector mod W, and in the quotient by that lifted line exactly 2^C(a,2) transverse maximal singular completions. Thus there are G such T.

## Applying compatibility and lift multiplicity
From session142, at least one of W=ker B and U=ker(B+I) is entirely even. Even size, same quadratic type: a maximal singular even space necessarily contains the all-one vector (singular and orthogonal to its even hyperplane). Both therefore cannot be even and disjoint. Choose which even shore; its count is the singular subspace count of the quotient by 1; choose an opposite shore as above, then apply the bilinear lift count 2^C(n−dimW−dimU,2). This gives the split/split and nonsplit/nonsplit expressions (the latter has one extra binary lift factor 2). In the mixed case the split maximal shore cannot be even (the all-one vector is nonsingular); the nonsplit even shore is a unique-section lift of a maximal symplectic quotient subspace, giving P_a(a), and there are G opposite completions. Lift multiplicity is 1.

Odd nonsplit: the radical-singular maximal shore has dimension m, contains the odd radical, and therefore forces the other shore to be even and of dimension a. Choose its quotient in S_a^−(m) ways and a disjoint singular complement in F ways. There are exactly two lifts, because the remaining dimension is two. In the reverse loss direction, the nonsingular shore attains m and cannot be even; the radical-singular shore is now an even a-space. Choose the same S_a^−(m) possibilities, but the opposite side comes from a disjoint symplectic Lagrangian in the quotient: exactly 3F choices as proved above, with unique singular section along the odd radical. Again two lifts. This proves counts in ratio 1:3. No lift can enlarge either kernel in a maximizing pair, by the already proved maximal sum (so there is no overcount). The split odd case is the idempotent census from session142.

## Exact examples and checks
For n=3 nonsplit quotient, the two loss directions have 2 versus 6 boards. For n=5 they have 40 versus 120 (total160). For n=7 they have 2880 versus 8640 (total11520). For even n4 both nonsplit gives16, mixed12, both split8. n6 gives640,240,96 respectively. These agree with the complete enumerations through n6 in session142; the formulas are proved for every n. The matching 1:3 ratio comes from exactly the three nonzero lines of one residual anisotropic binary plane, not an imposed prior.

## Links
[Opposite-diagonal gluing](https://github.com/eliottcassidy2000/math/commit/13ea86630de633a1a9ddd80328c23426b1dc6b48), [binary relabel eightfold moments](https://github.com/eliottcassidy2000/math/commit/4149ba557891d957256d9da0dc0510a8275b77fb), [rank-two tetrahedral support census](https://github.com/eliottcassidy2000/math/commit/45f1551fadef04f2f1c275da79be6a591fbbbf1b). Shannon's latest maximal trace pairing establishes that separate subspaces can achieve full rank under a scalar; here the shared nonsplit anisotropic plane forces one deficit and the exact three-way completion. The projective three-line microcosm is a literal finite analogue of the user's ternary trees and hidden tetrahedron, not a proof of an unrelated conjecture.
