# Relational circuit moments: the 6–12–24 ledger and reciprocity

This uses the earlier [circulation form](tournament_kahler_circulation_and_set_mapping_20261202/README.md), [path-indexed second moments](spanning_switch_second_moment_geometry_20261205/README.md), and [arithmetic comparison lanes](derived_tournament_reciprocity_20261205/README.md). The new bridge is a mixed inner product of real circuit currents in two marked reference orders. Do not identify real circulation with binary cut-switching holonomy, or presentation of reciprocity with a new proof of unrelated number-theoretic conjectures.

## The given quartic is a relational variance

On the ranks 0,...,r−1 one has
     
    B_r = r²(r²−1)/12 = sum_(i<j) (j−i)².
    
It is the Gram determinant of the constant and rank vectors, by Cauchy–Binet: the minors are precisely pair differences j−i. This explains the right-hand side of (pq−V)(pq+V)=B_r. The left side is the Gram determinant of an equal-diagonal two-probe Gram matrix with entries pq on the diagonal and V off it. The displayed equality equates areas squared, not the marked probes. It is insensitive to V→−V. In fact rotating the orthogonal coordinates “constant” and “centered rank” by 45 degrees gives an equal-diagonal realization, but has no reason to make that diagonal a product of specified primes. Without a definition of p,q,V one should not infer their arithmetic roles from the determinant.

If the displayed relation is an integer equation, it does imply residue tests. For an odd prime ℓ≥5 dividing pq but not r(r²−1), necessarily (3(1−r²)/ℓ)=1, by reducing 12V²≡r²(1−r²) modulo ℓ. Also if pq and r are odd, V is odd and B_r is divisible by 8; since v_2(B_r)=v_2(r²−1)−2, this forces r≡±1 mod 16. These are local gates, not a sufficiency theorem.

## Edge currents, circuit currents, and the denominator 24

Use one signed coordinate per unordered edge, and write it antisymmetrically as A_ij. Its divergence is d_i=sum_j A_ij. With the ordinary edge inner product the projected gradient is (d_i−d_j)/r, and P_circ subtracts this current. The circuit projection is divergence-free and leaves every triangular circulation unchanged. For arbitrary edge currents A,B,

    <P_circ A,P_circ B>
       = <A,B> − (d(A)·d(B))/r
       = (1/r) sum_(i<j<k) curl(A)_ijk curl(B)_ijk,

where curl(A)_ijk=A_ij+A_jk+A_ki. The first equality follows since the complete-graph Laplacian is r on the sum-zero subspace; the second also follows by expanding the triple sum. In a tournament, curl²=9 for a cyclic triple and 1 for a transitive one. Therefore, for c3 directed triangles,

    c3 = r(r²−1)/24 − ||d||²/8,
    B_r = (r/4)||d||² + 2r c3.

This is an exact split of the same relational variance into a boundary-divergence term and a cyclic-triangle term. The 24 is 12 times two in this normalization; a cyclic triple raises the squared curl by 8. The first-order scores already fix this *scalar* energy. It is a cross-comparison, not another unmarked norm, that can supply new information.

## Change the reference order: discrete curvature becomes an arithmetic read

Let A_0 be the transitive tournament on 0,...,r−1, and let A_a compare the least nonnegative residues of ai and aj modulo r, with a a unit. Let I(a,r) be the inversion count of this permutation and J(a,r) the number of triples whose cyclic order it reverses. Here J counts a relative reversal of two transitive orders, not directed triangles in either tournament.

The crucial conservation rule is **3J=rI**. Indeed translation of a triple on the residue circle preserves its cyclic-order sign, and multiplication carries translation by b to translation by ab. Thus every vertex lies in the same number of reversed triples. At the vertex 0 these triples correspond exactly to the inverted pairs of nonzero residues. Counting vertex–triple incidences proves the rule. There are six linear orders of a triple; the three cyclic rotations have one sign and the other three the opposite sign.

Define the signed circuit kernel C_r(a)=<P_circ A_0,P_circ A_a>. The triple comparison gives directly

    C_r(a) = (binom(r,3) − 2J(a,r))/r
           = (r−1)(r−2)/6 − (2/3)I(a,r).

There is also a second, independent read of the same kernel. Define s(a,r)=sum_(i=1)^(r−1) (i/r−1/2)([ai]_r/r−1/2), the classical Dedekind sum on units. The edge inner product is binom(r,2)−2I. For the divergence term write u_i=i−(r−1)/2, so d_i(A_0)=−2u_i. For i≠0, u_i is the unnormalized sawtooth i−r/2 plus 1/2. Since 0 is fixed and the nonzero sawtooths sum to zero,

    d(A_0)·d(A_a)/r = (r−1)+4r s(a,r).

Equate the two reads to obtain

    6 C_r(a) = 12r s(a,r) = (r−1)(r−2)−4I(a,r).

This recovers the classical Meyer inversion formula by local signed triples and a divergence subtraction. It gives an actual route from a second moment to the arithmetic sign, not a numerical coincidence about 6 and 12. By [Zolotarev's lemma in its odd-modulus form](https://arxiv.org/abs/1501.03544), for odd r the Jacobi symbol is (a/r)=(-1)^I=(-1)^J, and can be read from the above integer 6 C_r(a) modulo 8. For odd r the two signs of the kernel need not agree arithmetically: at r=7, a=1 versus a=−1 give C=5 and −5, with opposite symbols but identical Gram determinants. More directly, negating a reverses the marked residue circle order, leaving the unsigned energy unchanged.

## Exchange the two moduli, or all three reference orders

[Dedekind reciprocity](https://people.mpim-bonn.mpg.de/zagier/files/acta/73-4/fulltext.pdf) in these coordinates is

    6[p C_q(p)+q C_p(q)] = p²+q²+1−3pq    (gcd(p,q)=1, p,q>1).

Inserting the inversion read gives the classical weighted law

    4[p I(p,q)+q I(q,p)] = (p−1)(q−1)(p+q−1).

For odd moduli, dividing by four and reducing modulo two, followed by the sign lemma, gives quadratic reciprocity. Exactly on distinct primes both 3 mod 4 the two symbols are opposite, so the signs define a tournament without an externally chosen orientation; other lanes require additional marks.

For a three-modulus version let C_c(a,b) be the mixed current of the two transported comparisons at modulus c. Simultaneously permuting all labels shows C_c(a,b)=C_c(a b^(-1)) for units a,b modulo c. Rademacher's three-variable reciprocity (recorded in the same Zagier source) becomes

    6[ab C_c(a,b)+bc C_a(b,c)+ca C_b(c,a)]
       = a²+b²+c²−3abc

for pairwise coprime positive a,b,c (take the modulus-one kernel as zero). This keeps a precise three-reference gluing law rather than picking a single global observer. There is also a separate grid sign test: changing the lexicographic priority on a p by q rectangle reverses exactly binom(p,2)binom(q,2) pair comparisons. For odd p,q its sign is the familiar reciprocity defect. That equality of signs is a parallel combinatorial test, not a proof that the grid ranks themselves are the multiplication orders.

## A modest relational definition that survives finite gluing

A useful carrier is **a pointed directed residue circle, its translations, and the ordered comparison of two transported readings**. Retain the cross-kernel and its marks, rather than just the determinant. There is ordinary, exact algebra underneath it: on the pointed r-cycle, translation is the unique rotation sending 0 to a given site x, so x+y is the image of y under that rotation. The multiplication map m_a is the unique pointed map with m_a ∘ successor = translation_by_a ∘ m_a. This defines nonunits as well as units; multiplication of scalars is composition. Reduction modulo divisors respects these operations; the inverse limit is the usual profinite integers, with Z embedded as the orbit of 0 under positive and negative successor steps. This construction does not recover the Archimedean completion or a new arithmetic geometry from an unsigned moment, and it is not an absolute-shtuka category.

A sharp next test for a new definition is functoriality: which *marked* triangular comparisons survive reduction, CRT rearrangement, and change of observer, and what correction measures the ones that do not? The two- and three-modulus laws give nontrivial finite targets for that test. The angle of one unsigned Gram ellipse does not contain those choices.

Finite replay: enumerating all units at odd moduli 3 through 33 checks 232 cases of 3J=rI and of 12r s=(r−1)(r−2)−4I with exact integer arithmetic. The proofs establish both identities without that enumeration.
