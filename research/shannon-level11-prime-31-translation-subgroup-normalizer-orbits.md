# Level-11, p=31: subgroup lattice reads prime tournament symmetry, 204 versus 9 marked classes

The LMFDB isogeny class [11.a](https://www.lmfdb.org/EllipticCurve/Q/11/a/) consists of three curves y²+y=x³−x²+ax+b, coefficients (−7820,−263580), (−10,−20), (0,0). They share their weight-two newform. At prime 31 each has exactly 25 points (a_31=7), but their rational group types are C25, C5×C5, C25. Replay witnesses: on 11.a1, [5](2,12)=(9,0); on 11.a3, [5](4,10)=(0,30); on the middle curve, independent order-five points (0,6),(1,12), since the nonzero multiples of the first have x=0 or17. Point counts follow by direct substitution. Arithmetic data source: LMFDB. The known cyclic structural precedent is Llano, [Two characterizations of simple circulant tournaments](https://arxiv.org/pdf/1507.03623).

## Reading modules from an abelian translation group

Let A be a finite abelian group of odd order, and s:A\{0}→{±1} satisfy s(−x)=−s(x). A marked translation-invariant tournament has these signed antipodal direction choices. Set F(A)=2^((|A|−1)/2). All such tournaments are regular.

A module M (every outside vertex sees it uniformly) induces a regular tournament, because its vertices have identical external outdegrees. Any two overlapping incomparable modules would give a nontrivial one-way cut within one of these regular subtournaments: with x∈M\N, y∈N\M, their edge forces x→M∩N→y (or all arrows reversed), and uniformity extends to the full differences. Such a cut is incompatible with regularity. Thus translates of a module are equal or disjoint, and the module containing 0 is a subgroup. Two module subgroups are comparable. A subgroup H is a module iff s is constant on every nonzero H-coset.

Write P(A) for the number of prime orientations, meaning no proper nonsingleton module, with P({0})=0. Taking the smallest nonsingleton module subgroup, or A itself, gives the exact incidence recurrence
F(A)=sum_{0<H≤A} P(H) F(A/H)
for |A|>1. A prime restriction to H and arbitrary quotient orientation glue uniquely. In the cyclic case this is the signed ordered-factorization formula; over p^a the all-p factorization gives exact v₂(P)=a(p−1)/2.

For groups of order p² the only possible proper module subgroups have size p; their loci are disjoint. Therefore
P(C_{p²})=2^((p²−1)/2)−2^(p−1),
P(F_p²)=2^((p²−1)/2)−(p+1)2^(p−1).
In particular 4080 versus 4000 at p=5, before quotienting by relabelings preserving the marked translation group.

For subgroups H,K let I=H∩K, h=|H/I|, k=|K/I|. Their loci have minimum distance |I|(h−1)(k−1)/4 in antipodal direction slots. Off the two axes in (H+K)/I, one board depends on the H-coordinate only and the other on K only. Each sign list is balanced, so exactly half of these product cells disagree; lift by |I| and divide by two for antipodal pairs. Equality is realized with matching signs on the axes and on I, and common quotient signs outside H+K. The six line loci for F5² therefore have distance exactly four; one erroneous direction slot still allows unique module-line recovery given a decomposable original board.

## Marked normalizer orbit theorem, for every odd prime p

We now quotient by group automorphisms of the marked A, not arbitrary tournament isomorphisms. The translation group acts trivially on the sign masks, so this equals the normalizer-orbit count. All tournament automorphism groups have odd order, because a nontrivial involution swaps an arc. Thus only odd-order elements contribute to Burnside.

For C_{p²}, put G=p(p−1). For odd d|p−1 the φ(d) elements of order d fix 2^((p²−1)/(2d)) masks; their module locus contributes 2^((p−1)/d). Elements with order pd fix only the module locus, by constancy on every nonzero coset of pC_{p²}. Hence the prime marked orbit count is
(1/G) sum_{odd d|p−1} φ(d)[2^((p²−1)/(2d))−2^((p−1)/d)].
At p=5 this is 4080/20=204. The 16 nonprime boards have stabilizer of order five and split into four orbits, since multiplication acts diagonally on the two C5 masks.

For A=F_p² write G=(p²−1)(p²−p), and for a linear map g let d,e be the orders of its eigenvalues in the relevant splitting field. Odd-order elements have the following prime fixed counts and multiplicities:
- scalar λ of odd order d: 2^((p²−1)/(2d))−(p+1)2^((p−1)/d); one element per λ.
- split distinct eigenvalues λ,μ of odd orders d,e: 2^[(p−1)/(2d)+(p−1)/(2e)+(p−1)²/(2 lcm(d,e))]−2·2^[(p−1)/(2d)+(p−1)/(2e)]; one conjugacy class per unordered pair, size G/(p−1)².
- nonsplit eigenvalue α∈F_{p²}\F_p of odd order d: 2^((p²−1)/(2d)); one class per Frobenius pair, size G/(p²−1).
- nontrivial Jordan element with odd-order scalar part: zero prime fixed masks, since the p-part makes signs constant on the nonzero cosets of its fixed line.

The fixed-mask rule counts antipodal cycles, whose lengths equal vector orbit lengths when the map has odd order. Subtract only invariant module lines: a map fixing a board must preserve its unique proper module subgroup. The fixed inner and quotient masks then multiply. Sum the listed contributions and divide by G.

At p=5 the only prime-contributing scalar is the identity (4000), and the only nonsplit odd element orders are 3, with one conjugacy class of 20 elements fixing 16 prime orientations each. The prime count is (4000+320)/480=9. The eight generic prime orbits have trivial linear stabilizer; the ninth has stabilizer C3. Indeed no prime orientation has a 5-element in its stabilizer, and there are ten C3 subgroups, each fixing 16 prime masks, so 160 masks have stabilizer of order three. The nonprime locus is a single orbit (all lines conjugate, and their two C5 signs rotate independently).

The exact marked class distinction is therefore **204 versus 9 prime orbits** (208 versus 10 including nonprime), even though the level-11 newform and the point count agree. This is an explicit read from the group diagram, not just a finite tournament enumeration or a claim to determine all A000568. The 25-cycle Burnside sector of the aggregate prime cycle index sees the cyclic count, while the elementary case marks the full elementary abelian regular group. The unmarked tournament automorphism group may differ from the marked normalizer.
