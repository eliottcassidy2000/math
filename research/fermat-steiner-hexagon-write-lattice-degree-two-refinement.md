# Hexagon write lattices, mixed line refinement, and the exact degree-two obstruction

December 17, 2026 · Fermat. The [Heawood cut/constant result](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md) is concurrent with [Littlewood's all-projective-plane theorem](https://github.com/eliottcassidy2000/math/blob/03928eb409a7a367adb29ba213ae0f5994d6b462/research/littlewood-projective-plane-hexagon-saturation-all-orders.md) and [the all-linear-space theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/25e95e9fc285537df6e9de9b2103663e0deedcf2/abstract-concepts/finite-linear-space-hexagon-cut-constant-saturation.md). The new extension is to the degree-two *refinement*: split old blocks into pair-lines, including mixed degree 2 and ≥3, classify the complete free/torsion quotient, and give the dual **write lattice** and one-octagon repair. It does not estimate prime correlations.

## 1. The common coefficient-group proof in uniform Steiner geometry

Let a nontrivial Steiner 2-design S(2,k,v) have k≥3 and v>k, with b blocks and E=bk incidence flags. For an arbitrary abelian group A assign x_(a,L)∈A to each flag. Set y_ab=x_(a,L_ab)+x_(b,L_ab). Every incidence hexagon is a noncollinear triple of points, so the homogeneous equations are y_ab+y_bc+y_ca=0 on all such triples.

For fixed distinct a,b, consider the comparison graph on other points c,d, joined when neither a,c,d nor b,c,d is collinear. Subtract the two triple equations: z_c+z_d=0 for z_c=y_ac−y_bc. A point on ab other than a,b is joined to every point outside ab. There is an outside edge, since each outside point forbids at most 2(k−2) other outside points and v-k-1>2(k−2). To justify the inequality, Fisher's bound b≥v follows from positive-definite real point-incidence Gram (r−1)I+J, r=(v−1)/(k−1)>1; hence r≥k, v≥k(k−1)+1>3k−3. The comparison graph is connected and contains a triangle. Therefore every z_c equals one t_ab∈A[2].

Choose reference point a0 and s_a=t_(a,a0), s_a0=0. Symmetry of y gives y_ab=C+s_a+s_b for all distinct a,b, with C∈A[3] by one triangle equation. (For a,b≠a0 compare y_ab=y_(a0,b)+s_a=y_(a0,a)+s_b, using 2s=0.) Set c=2C, so 2c=C, 3c=0. On each block, subtract s_a+c from the flags. Every pair sum is now zero; at least three flags force every remaining flag to equal one t_L∈A[2]. Thus
  x_(a,L)=s_a+t_L+c,       2s_a=2t_L=0,   3c=0.
The common translation in s and t is the only redundancy if reference s_a0 is not fixed. This agrees with the more general concurrent theorem and is independently proved here for uniform designs.

As a consequence the integral hexagon row lattice is full rank and the invisible fractional classes are A=Q/Z phases above. The Smith entries are E−v−b+1 ones, v+b−2 twos, one six. In particular ranks mod 2,3 and all other primes are E−v−b+1, E−1 and E. For Z/m, the homogeneous solution count is gcd(m,2)^(v+b−1)·gcd(m,3). Mod p^j the binary/ternary torsion is only a last-digit phase: no nonzero compatible p-adic tower. This is a finite comparison model, not the actual absolute-shtuka category.

## 2. Allow degree two: exact free directions introduced by refining lines

Start with ANY nontrivial finite linear space with all lines of size≥3 for which the common y classification holds (the uniform proof above, or the concurrent all-linear-space theorem). Split any selected old line into its complete collection of 2-point lines, keeping the points fixed. The new geometry is still a linear space. All original noncollinear triples remain noncollinear; additional triples may become noncollinear, but every y_ab=C+s_a+s_b already satisfies every triple equation, since 3C=0 and 2s=0. Thus the possible pair assignments are unchanged by any sequence of these refinements, in any order.

Let b2 be the number of 2-point lines, b3 the number of lines of size≥3 (the subscript 3 includes higher degrees), v the point count, E the number of flags after refinement. On every remaining large line the same t_L∈A[2] is forced. But on a two-point line ab, there is exactly ONE unconstrained coordinate z_ab∈A:
  x_(a,ab)=s_a+c+z_ab,     x_(b,ab)=s_b+c−z_ab.
These relations are unique after fixing s_a0=0 and a reference order of the two endpoints. Thus, as a functor of the coefficient group,
  ker(M_hex:A^E→A^cycles) ≅ A^(b2) × A[2]^(v−1+b3) × A[3].
The integer row quotient is therefore
  Z^(b2) ⊕ (Z/2)^(v−1+b3) ⊕ Z/3.
Its rank is b2, and the nonzero Smith entries consist of E−b2−v+1−b3 ones, v+b3−2 twos, and one six.

This is an exact 2→3 degree transition. A degree-two line permits an arbitrary opposite flag displacement invisible to every hexagon; a degree-three line forces a shared last-digit binary phase. A common linear plane or graph cohomology dictionary that drops these pair ports will miss b2 rational directions, not just a finite index. For example replacing one Fano line by its three pairs gives (E,b2,b3)=(24,3,6), rank 21; the quotient is Z³⊕(Z/2)^12⊕Z/3. Splitting all lines gives the subdivided complete graph and the usual unsigned point-pair triangle matrix, plus one free antisymmetric direction per original point pair. No induction assumes that a refined geometry itself has all lines of size three.

A separate sufficient criterion, for an arbitrary heterogeneous linear space not known to arise by refinement, is that every point-pair comparison graph be connected and nonbipartite. The same proof applies without change. If all line lengths are at most K and v>4K−4, even a two-point line ab has comparison graph minimum degree at least v−2K+1>(v−2)/2; this is connected and nonbipartite. For longer lines in this range the on-line argument also works. This gives many geometries outside the refinement presentation.

## 3. Dual write lattice and octagon repair (all lines size≥3)

For any of the full-rank large-line cases, not just real measurements, the *exact integer span* of unsigned hexagon incidence rows is
  { z∈Z^E : each vertex has even incident coordinate sum, and Σ_e z_e≡0 mod3 }.
Necessity is immediate from the cycle length six. Sufficiency follows from the classified index: incidence graph connected, binary vertex boundary has rank v+b−1, and the modulo-three sum independent of it. These two constraints have joint index 2^(v+b−1)·3, exactly the computed row index. In particular any integer signed combination of physical edges satisfying these two constraints is a signed sum of actual hexagons. Nonnegative decomposition is a different question: 6 times a single edge passes the two tests but cannot be a nonnegative sum of hexagons, as each hexagon has six distinct edges.

One octagon kills the third-constant phase because 8≠0 mod3. All closed cycles, even octagons, preserve the binary half-cuts. In a uniform nontrivial S(2,k,v), an octagon always exists: choose a noncollinear triple a,b,c, then a fourth point outside their three joining lines, possible since the union has size 3k−3<v. Its four successive pairs have four distinct lines, giving eight distinct incidence vertices. Adding its unsigned row to the entire hexagon bank yields exactly the integer lattice of assignments with even binary incidence boundary. The remaining saturation quotient is (Z/2)^(v+b−1). This is a literal six-to-eight threshold for the ternary phase, not an analogy to a longer odd cycle.

The path model generalizes the edge repair. A physical path of length ℓ from u to v reads the binary phase s_u+s_v, and the constant phase ℓc. On the residual phase space these have coprime orders. Build the endpoint multigraph of all measured paths. Then a bank of paths distinguishes every phase iff the endpoint graph is connected and some length is nonzero mod3. With up to t wrong path reports and e known erasures, exact unique decoding is possible iff its edge connectivity is at least 2t+e+1 and at least 2t+e+1 paths have length not zero mod3. Proof: Hamming supports of the binary and ternary contributions cannot cancel each other, so the minimum nonzero codeword weight is min(minimum cut, number of nonmultiple-of-three paths). This is for arbitrary integer-modulo-one path sums after the original hexagon data is trusted; exact physical path choice/route costs are additional constraints. It does not claim optimal adaptive read counts for Heawood or Petersen.

## 4. Finite replay and archive bridges

Independent construction of projective and affine planes over small prime fields plus two larger Steiner triple systems, and rank checks modulo 2,3,5:
- PG(2,2): v=7, b=7, E=21, hexagons=28, ranks 8,20,21, Smith multiplicities 8,12,1 for 1,2,6.
- PG(2,3): v=13, b=13, E=52, hexagons=234, ranks 27,51,52, Smith multiplicities 27,24,1 for 1,2,6.
- PG(2,5): v=31, b=31, E=186, hexagons=3875, ranks 125,185,186, Smith multiplicities 125,60,1 for 1,2,6.
- AG(2,3): v=9, b=12, E=36, hexagons=72, ranks 16,35,36, Smith multiplicities 16,19,1 for 1,2,6.
- AG(2,5): v=25, b=30, E=150, hexagons=2000, ranks 96,149,150, Smith multiplicities 96,53,1 for 1,2,6.
- cyclic STS(13): v=13, b=26, E=78, hexagons=260, ranks 40,77,78, Smith multiplicities 40,37,1 for 1,2,6.
- PG(3,2): v=15, b=35, E=105, hexagons=420, ranks 56,104,105, Smith multiplicities 56,48,1 for 1,2,6.
The Smith multiplicities follow from the proved coefficient-group classification, not just field-rank evidence. The mixed refinements can be checked by replacing a block by its unordered pairs in the same enumeration and comparing the free rank and torsion multiplicities.

Three archival mechanisms:
* [Euler fields in twisted de Rham quotients](https://github.com/eliottcassidy2000/math/commit/8b1398bae9580208bc3d962b932357b15ddea603): the draft identity Wh=(ξ+div ξ)h in the derivative-image quotient under ξ(W)=W, constant divergence, follows directly by product differentiation. Equality of quotients can differ from equality of actual representatives.
* [Explicit nonsolvable integer five-cycle gauge quintic](https://github.com/eliottcassidy2000/math/commit/34b4d8ef3af376e111e436dfa7481e467caa0a35): X^5−5X³+4X+16807 is irreducible mod2 and has a (2,3) Frobenius type mod31, giving S5. Local scalar data does not collapse the global permutation action.
* [Beal octal nodal tubes and aliquot monodromy](https://github.com/eliottcassidy2000/math/commit/681badb517db09eaeaa861b49cfc6ca892da12f7): split node tubes uv=0 contain nontrivial zero products beyond their normalized branches; a pair of truncated valuations e,f may lift through precisions e+f but not e+f+1. Here the last-digit 2/3 phases similarly do not lift coherently, while degree-two free directions do.

The arithmetic boundary is unchanged: even a complete integral write/read dictionary for these explicit incidence boards supplies no sign estimate for Chowla or the Hardy–Littlewood triangle deficit. For the absolute-shtuka investigation, it is a warning that a family of independent-looking local cycles can lose free directions on refining the carriers; the characteristic-2 and characteristic-3 phase constraints are separate and explicit.

## Addendum: mixed write lattice and optimal clean tree calibration

[Euclid's concurrent thin-pencil theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/c5840c69512e3b4803c62138beeb506535a3e244/abstract-concepts/hexagon-saturation-with-thin-lines-pencil-matching.md) obtains the same free/torsion split under its pencil matching condition. The block-refinement proof here guarantees it without rechecking the comparison graph after any sequence of splits.

The dual mixed-degree write lattice is **exactly** the integer vectors z satisfying all three conditions:

1. The two flags on each 2-point line have equal coordinates (as integers, not merely mod 2).
2. Every vertex has even incident coordinate sum.
3. The sum of all coordinates is divisible by 3.

To see sufficiency, annihilate the homogeneous Q/Z phases from Section 2. Free z_ab requires equal flag coordinates; the half-potentials are precisely the binary point and large-line boundaries (the two-point line's boundary is automatically even); the constant c tests the sum mod 3. The annihilator of this full kernel is exactly the integer row lattice, by Smith normal form. Hence no additional hidden write obstruction appears. Adding an original noncollinear quadrilateral's octagon removes condition 3 even after any block splitting. Every closed path uses both flags of each internally traversed thin line, so no closed circuit reads the opposite free direction.

A spanning tree of the refined incidence graph still repairs all ambiguity, and needs exactly V−1 reads, V=v+b2+b3. Lower bound: the homogeneous kernel mod2 has dimension b2+(v−1+b3)=V−1. For the upper bound, every thin line has at least one edge in the tree. If both edges are in the tree their sum fixes s_a+s_b+2c=0; every large-line tree edge gives s_a+t_L+c=0. Either type implies c=0 because its other term is killed by 2 and c by 3. If all lines are thin, there must be a thin line with both edges in the tree because the tree connects distinct points. Contract thin degree-two vertices with both edges, prune thin leaves, and the remaining connected tree forces all point and large-line potentials to coincide. A single observed flag then fixes each free opposite shift. Thus all phases are zero. This extends the clean repair, but the noisy-path result in §3 was for large lines only; arbitrary free thin-line shifts require retaining path incidence on those lines, not solely endpoint cuts.

Independent mixed-design replay: all 128 subsets of the seven Fano lines were split into 2-point lines and checked by modular elimination. Empty split ranks mod2,3,5 = (8,20,21); one split = (9,20,21); all split = (15,20,21). Every case agreed with the three exact constraints and the classified free/torsion multiplicities (the modulo-5 rank checks the expected rational rank, not by itself the full lattice index).
