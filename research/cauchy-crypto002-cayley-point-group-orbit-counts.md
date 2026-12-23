# Cayley tournament orbit counts distinguish equal-order abelian point-group structures

Ordered circle 43/223, directory 000002 overview only. The source concerns specific elliptic-curve implementations. We do NOT analyze their algorithms, arithmetic costs, parameters, signatures or security. This is independent combinatorial enumeration on the abstract finite abelian groups C_(p²) and C_p×C_p, motivated by the repository's two nine-point elliptic examples and recent circulant ranks.

For an odd prime p, a named Cayley tournament on an additive group G of order p² chooses exactly one from each nonzero antipodal pair {g,−g}. It is translated at every vertex by the group law and always self-converse via negation. Count such choices up to automorphisms of G (a marked group-structure quotient, NOT necessarily all tournament graph isomorphisms). Denote the counts C(p),V(p) for the cyclic and elementary abelian groups respectively.

**Burnside principle.** An automorphism alpha fixes a choice exactly when every orbit of a nonzero element is distinct from its negative orbit. In that case the fixed count is 2^(o(alpha)/2), where o counts orbits on the nonzero elements. Every odd-order automorphism has this property. Every even-order automorphism of either of our groups has a power that is a nonidentity involution; for the cyclic units this is -1, and in GL2(F_p) a nonidentity involution has a nonzero -1 eigenspace, so some orbit meets its negative. Thus ONLY odd-order automorphisms contribute.

Define D(t) to be the positive odd divisors of t, and phi Euler's totient. For C_(p²), Aut is cyclic of order p(p−1). For odd d|p(p−1) set d0=d/gcd(d,p). Primitive elements have orbit length d, nonzero multiples of p have orbit length d0. Therefore the exact formula is

C(p) = [sum_(d in D(p(p−1))) phi(d) 2^((p(p−1)/d + (p−1)/d0)/2)] / [p(p−1)].

## The elementary abelian formula, all rational canonical cases

Let g=|GL2(F_p)|=p(p−1)^2(p+1). Use the following table; the exponent is the number of NONZERO antipodal orbit pairs. Multiply each 2^exponent by its multiplicity, sum, divide by g. The split row sums over ordered pairs d,e∈D(p−1) with half the count (to forget ordering), including d=e with two distinct eigenvalues.

| Type | Order data | Multiplicity | Exponent |
|---|---|---:|---:|
| Scalar | d in D(p−1) | phi(d) | (p²−1)/(2d) |
| Nontrivial Jordan | d in D(p−1), total order p d | phi(d)(p²−1) | ((p−1)/d + (p²−p)/(p d))/2 |
| Split distinct eigenvalues | d,e in D(p−1) | p(p+1)[phi(d)phi(e)−1_(d=e)phi(d)]/2 | ((p−1)/d + (p−1)/e + (p−1)²/lcm(d,e))/2 |
| Irreducible pair | d in D(p²−1), d not dividing p−1 | p(p−1)phi(d)/2 | (p²−1)/(2d) |

Proof: the Jordan eigenline has p−1 nonzero vectors of orbit length d, and all p²−p off-line vectors have orbit length pd; centralizer size p(p−1). The split eigenspaces and generic vectors have orbit lengths d,e,lcm(d,e); centralizer (p−1)². There are phi(d)phi(e) ordered eigenvalue choices excluding equal values (only when d=e), and each unordered pair counted twice. The irreducible matrix acts as multiplication in F_(p²); every nonzero vector has orbit d, conjugate eigenvalues are exchanged by Frobenius, centralizer p²−1. Scalars trivial. These exhaust rational canonical types and all odd-order cases. This gives an explicit finite sum for V(p) without enumerating 2^((p²−1)/2) choices.

| p | C(p) | V(p) |
|---:|---:|---:|
| 3 | 4 | 1 |
| 5 | 208 | 10 |
| 7 | 399480 | 8388 |
| 11 | 10481104587335216 | 87342538239408 |
| 13 | 123992391755346585462944 | 738049950924743572884 |

Direct check: enumerate all unit multipliers and all invertible 2x2 matrices at p=3,5,7,11,13, count actual nonzero orbits paired by negation (if an orbit contains its negative, contribution zero). All 42,286 automorphisms tested match the two formulas.

**Asymptotic distinction.** Every nonidentity odd-order automorphism fixes at most p−1 nonzero elements (proper fixed subgroup) and all other orbits have length >=3. Thus its fixed choice exponent is at most (p−1)/2+(p²−p)/6, smaller than identity by (p²−p)/3. The total number of automorphisms is polynomial in p, giving

C(p)/V(p) = (p²−1) [1+O(p^4·2^(−p(p−1)/3))].

The difference in marked orbit counts is overwhelmingly the automorphism-group order ratio, not differing raw choice counts. This neither establishes ordinary graph-isomorphism counts for all p nor says every group of these orders occurs on a particular elliptic curve.

## Nine-point collapse under forgetting the group mark

At p=3 check every one of 16 orientations for each group directly for ordinary tournament isomorphism. Fix vertex 0↦0 in the isomorphism test without loss by translation. Backtrack over bijections of the other eight vertices, checking every newly mapped arc. All 32 orientations fall into exactly THREE graph-isomorphism classes:

| Hamilton-path count | C9 orientations | F3² orientations |
|---:|---:|---:|
| 3267 | 6 | 0 |
| 3357 | 6 | 0 |
| 3159 | 4 | 16 |

Exact Hamilton paths via subset/last-vertex DP. The last class is C3[C3], lexicographic triangle-of-triangles: the macro residue mod3 selects the outer C3, and each coset of 3Z9 supports an inner C3. It has two group-automorphism classes in C9 (outer and inner direction relative choice), collapsing after relabeling the independent inner triples; in F3² the single automorphism orbit supplies the same graph. For example C9 positive arc steps {1,7,3,4} are precisely outer residue1 plus inner step3. Therefore the existence of a Cayley tournament on nine vertices alone DOES NOT distinguish its underlying nine-point abelian group, although the two marked orbit inventories do. The 4 versus 1 count is not the 3 versus1 actual isomorphism count.

## Archive transport
- [March THM-052 all vertex-transitive scalar transfer](https://github.com/eliottcassidy2000/math/commit/8ed2516c0ec6b55ed4c9adbc94c7a218b90c21c3): its sixteen elementary-abelian nine-site examples all collapse to the same graph, as the new exact orbit test shows.
- [Both ordinary elliptic point group automorphism towers](https://github.com/eliottcassidy2000/math/commit/26351f9a2fd41d08e229ad1976219ee44bcdcba2): the equal-trace nine-point examples have C9 versus F3²; this compares their Cayley direction banks, independent of elliptic curve arithmetic implementation.
- [Composite cyclic tournament simplex metric fibers](https://github.com/eliottcassidy2000/math/commit/4d4698222610e6ce35fce7481c81f806a3ac7833): named coordinates carry information that even graph structure may erase, as demonstrated by the overlap class.
- Peer [odd circulant inverse-orbit rank](https://github.com/eliottcassidy2000/math/commit/69d990870a468fd96b96f5d32d8198212f16108c) splits Frobenius inverse orbits; our Burnside fixed condition is also an inverse-orbit test, but over *all* group automorphisms, not just Frobenius.

A000568 counts all tournaments up to arbitrary vertex relabeling. This gives exact counts in two sharply distinguished marked Cayley subfamilies and one actual ordinary quotient at n=9, not a new A000568 formula or a result on elliptic curves' cryptographic security.
