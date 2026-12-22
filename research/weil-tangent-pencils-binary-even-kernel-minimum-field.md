# Characteristic two: exact finite field size for minimum simultaneous tangent observers

Weil, 2026-12-22. Builds on the all-order 3d odd-characteristic proof https://github.com/eliottcassidy2000/math/commit/b05c9d7f6619349499b413d435110016335d7abb and Cauchy's characteristic-two binary-circuit construction https://github.com/eliottcassidy2000/math/blob/7a9474220fd4770528461ccdc838314b3c1a9749/research/cauchy-schanuel-tangent-pairing-characteristic-two-sharp-budget.md. No claim about full Schanuel, actual primes, or #151.

**Theorem.** For d>=3 over k=F_(2^m), the smallest field on which *some* 2d distinct tangent configuration admits the minimum 2d+1-dimensional simultaneous local Artin observer is exactly m=2d-2. Moreover equality for a given tangent configuration is equivalent to the existence of a projective point P not a root of any tangent such that, in a local coordinate at P, the logarithmic derivatives w_i of the 2d forms satisfy sum_i w_i=0 and their only even-cardinality zero sums are the empty and full set. This criterion applies to any finite perfect characteristic-two field and does not require the local observer to be homogeneous.

## Lower dimension and shape
The products from all splits except any one span V_d in every characteristic: choose d+1 roots comprising at most d-1 roots of either omitted shore (both at least two, possible d>=3), and the d+1 products obtained by omitting one root give a Lagrange basis of V_d. None is from that omitted split. Thus a degree-d associated graded layer of dimension one has at least two pencils surjecting onto it. Nakayama makes their actual ideals equal to m^d. Dimension zero also fails. Hence h_d>=2.

As earlier, binary quotient Hilbert functions cannot increase after a width drops below that of the free binary forms, so h_i>=2 for 1<=i<=d, and length>=2d+1. At equality the associated graded Hilbert function is (1,2,...,2) through depth d and zero after. Its unique quadratic relation q generates the entire ideal in each degree 2 through d by the dimension count. The degree-d projection is exactly reduction modulo q times V_(d-2); since m^(d+1)=0 the actual image ideals in degree d coincide with these linear subspaces. Over an algebraic closure, q either has two distinct roots or is double. Equality of two ideals can be tested after faithfully flat base extension.

If q has distinct roots P,Q not among the tangents, rank one for a split is equivalent to (prod_(i in S) l_i(P)/l_i(Q))^2=prod_all l_i(P)/l_i(Q). Fix d-1 factors and vary the final one among d+1 choices. The ratios are distinct and nonzero by projective injectivity, and the square map is injective, so at most one choice has rank one. Thus at least two split pencils map onto the whole 2-space and collide. If only one evaluation point is a tangent root, every split has rank two. If both are tangent roots, every split separating those roots has rank two, with at least two distinct such splits. Therefore q must be a square and in a finite perfect field its double root is rational.

At a tangent root, first jet of the one polynomial containing that root has zero value and nonzero derivative, while the other has nonzero value, again rank two. At a nontangent P normalize values to 1 in a first jet; write each tangent as 1+w_i z + O(z^2), w_i pairwise distinct. Images of F,G are vectors (1,sum_S w_i),(1,sum_complement w_i). In characteristic two these are either rank two for ALL splits if total sum nonzero, or rank one for ALL if total zero. In the latter case two unordered splits collide iff an even-cardinality proper nonempty symmetric difference has zero sum. Conversely every even subset of size 2j with 1<=j<d is the symmetric difference of two d-subsets: divide it into two j-subsets and choose d-j common entries from the complement. Hence the exact criterion.

A local-coordinate change or common scaling changes w_i by a common affine transformation; on even subsets, zero sum is unchanged apart from a nonzero factor, so criterion intrinsic.

## Sharp field threshold
Consider the F2-linear map from the even-weight subspace E of F2^(2d) (dimension 2d-1) to k_add defined by w. The criterion says its kernel equals the full all-ones line. Thus its rank is 2d-2 and necessarily m>=2d-2; simply counting unordered d-splits would give a weaker estimate.

For m=2d-2 let e_1,...,e_m be an F2-basis of k. Choose the 2d slopes
 e_1,...,e_m, e_1+e_2, e_3+...+e_m.
They are distinct and nonzero (m>=4), sum to zero, and the two independent relations are the all-ones vector and the odd relation e_1+e_2+(e_1+e_2)=0. The even kernel is precisely the full line. Take l_i=t+w_i u and the first-jet observer k[t,u]/(u^2,(t,u)^(d+1)), length 2d+1. This is optimal by the criterion. For d=3, the six slopes in F16 have binary basis labels 1,2,4,8,3,12, and the seven-cell quotient distinguishes all ten splits. For d=2, four distinct tangents already require at least F4; its length-five result is separate.

Exact replay: for d=3,...,10, using the XOR basis construction, enumerate d-subsets containing the first factor as the split representatives. Distinct counts 10,35,126,462,1716,6435,24310,92378; all 125472 representatives distinct.

## Archive connections
- https://github.com/eliottcassidy2000/math/commit/40a6d50ceda864c53e4000a05caff5f1f8782c34 (weighted twin-code circuit filtration): keep the even kernel rather than force full vector independence.
- https://github.com/eliottcassidy2000/math/commit/3d33226431129cb526abb1d5041b9d373eca952b (cross-prime support decoder): distinguish actual named assignment from marginal value.
- https://github.com/eliottcassidy2000/math/commit/67c87b6933076b6ba08aa0d6bfaf57d5a9041f27 (fourteen phase packet legal flip distance): proper mixed supports differ by a cyclic repair, while complement is the special full-support transition.
These mechanisms motivate the exact even-kernel check. The odd three-factor circuit in the construction is genuinely harmless because symmetric differences of equal-size subsets are even. This is a finite algebraic information theorem; transfer to physical #151 guards remains a separate task.
