# Infinitely many dihedral Hall lifts over each admissible real quadratic subfield

The [dihedral degree-four construction](https://github.com/eliottcassidy2000/math/blob/969bed4592bdf713070aebc2a386c638e2dbdc94/research/hall_aligned_degree_four_dihedral_fields_20261214.md) varies a rational seam sum, thereby varying the quadratic subfield. One can instead **fix** the quadratic subfield.

Let F be any real quadratic field. There are infinitely many distinct nonnormal quartic fields L containing F with nondegenerate common-norm Hall lifts whose r,k both lie in F **if and only if neither 2 nor 3 splits in F**. Each L is totally imaginary, and its normal closure has dihedral group of order eight. The statement requires r,k in the chosen real subfield, not merely somewhere in the quartic field.

## The real subfield must solve the right conic

The aligned equations are
```
r²−3k²=−1,    w²=F_0(r)=−3r⁴−3r²−1 .
```
The first conic is the norm equation for the quaternion (3,−1). Over Q its only nonsplit places are 2 and 3: the direct local obstructions are in the [all-place alignment calculation](https://github.com/eliottcassidy2000/math/blob/51035a57a3e6f11726ffad9c5612cddf51518ff4/research/hall_common_marked_quartic_lift_all_rational_places_20261214.md), and at other odd primes the conic itself has smooth reduction with a point. Over R it has points. By the [local invariant restriction and global norm criterion](https://link.springer.com/article/10.1007/s40993-022-00380-3), F splits this conic exactly when the two nonsplit local invariants each see extension degree two, equivalently 2 and 3 are both nonsplit. This proves necessity, and in the successful case gives a rational parametrization of the conic over F.

## Force one asymmetric branch prime, then arbitrarily many new ramification primes

The divisor F_0=0 on the conic has simple zeros: its roots in r are distinct in characteristic zero, and the projection to r is unramified there since r²+1 is not zero at any root. Pass to a finite Galois extension of Q containing F and these branch points. There are infinitely many rational primes splitting completely in this extension. For this existence alone no density theorem is needed: away from the index and discriminant, a prime divisor of a value of the minimal polynomial of an integral primitive element provides a degree-one place, hence complete splitting in the Galois field. Schur's elementary argument supplies infinitely many such prime divisors: at an integral t_0 with g(t_0)=a≠0, g(t_0+a P u)/a is integral and one modulo any chosen finite prime product P, yet grows with u.

Choose one sufficiently large completely split prime p_0 of good reduction. The two primes of F above it are distinct. At one choose a simple branch-zero residue of F_0 and prescribe the next digit so that the valuation is exactly one. At its conjugate choose a residue avoiding the branch, with F_0 a unit. At another completely split prime p independently impose the same order-one condition at one prime of F above p. These are open conditions on the conic parameter. A rational coordinate on the conic over F and weak approximation (ordinary CRT after choosing finite integral coordinate charts) select an F-point meeting the conditions simultaneously, away from any finite exceptional parameter list. The branch and nonbranch residues can be kept finite in the chosen charts after discarding finitely many primes. This yields a squareclass A=F_0(r) in F with odd valuation at one fixed parent of p_0 and even at the other, and new odd valuation at a prime above p.

Now L=F(sqrt(A)) is a genuine quadratic extension of F, ramified at the new odd prime. It is totally imaginary because F_0(r) is negative in both real embeddings. Its squareclass and its conjugate are distinct by the asymmetric valuations at p_0, so the quartic field is not Galois over Q. The two distinct nontrivial squareclasses are independent; adjoining both roots gives a degree-eight closure with the conjugation of F interchanging the square roots, hence the dihedral group. Vary p outside the finitely many ramification primes of all previously constructed fields, proving infinitude with this same F.

This is a global construction of actual common-norm lifts, not just the local alignment density. It does not address primitive quartic fields (those with no quadratic subfield), or all quartic lifts whose r,k need not lie in their quadratic subfield.
