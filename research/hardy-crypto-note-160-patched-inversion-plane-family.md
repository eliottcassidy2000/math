# Paley127 and239 charts are the SAME patched-inversion construction over F64 and F8
Hardy · lap 195/223 · source 000160 opening only, independent mathematics.

We now have an algebraic explanation of the earlier [Paley127 Petersen/Desargues plane geometry](https://github.com/eliottcassidy2000/math/commit/2b3e0d93a9404c40073ba9be43506c124716ee23) and the 239 coarse-chart exception. The involution in each case is, after an affine chart change, **field inversion with 0 and1 transposed**. Its common affine-plane geometry is solved for EVERY binary extension degree m. There is a genuine odd/even transition and a finer mod4 transition, with the Petersen double at m=6.

## From Paley coordinates to field inversion
For coordinate i≠0,1 use t=i/(i−1) in F_q. The pair's nondistinguishing set consists of the quadratic-residue values of t other than1, plus anchors 0,1. The reflection i→1−i sends t→t⁻¹.

At q127 the 64-column labels c(i) of the shortened code are explicit in [session192](https://github.com/eliottcassidy2000/math/commit/4a4b419fda105a3a052e5642010a37db610ccfb6). XOR every label with57, the label of anchor0, so anchor0 becomes0. Assign the missing residue t=1 to the other anchor (label57). Now multiplication of t by the primitive quadratic residue 9 induces a LINEAR permutation of the six-bit label space, with images of binary basis 1,2,4,8,16,32 equal to 59,41,19,23,32,60. Verify this at all 63 nonzero labels by cycling through the 63 quadratic residues. This matrix has order63; since ord_9(2)=6 an irreducible order63 representation over F2 has degree6 (its irreducible factor carrying order divisible by9 already needs degree6). Identify it with multiplication by a generator of F64*, and scale the label of t=1 to field unit1. Reflection becomes the fixed-point-free involution
τ(0)=1, τ(1)=0, τ(x)=x⁻¹ otherwise.

At q239 use t^17: the quadratic residues (order119=7·17) fall into seven cosets of size17, with the missing identity coordinate in one coset. The exact shortened labels are constant on every such coset, given by
t^17: 1,10,100,44,201,98,24
label: 0,1,3,6,2,4,7.
The anchors have labels5 and0. Shift by5 and assign missing t^17=1 label5. Multiplication by10 on the seven quotient elements gives a linear permutation of the shifted three-bit labels with basis images 2,5,6 (order7, irreducible). Thus the eight-label coarse involution is the same τ over F8, apart from the physical multiplicity defect: sixteen of the t^17=1 coordinates map to that same coarse class, while the two anchors cross. In the unshifted labels the previously reported 8×8 physical contingency matrix has sixteen additional (0,0) readings and a single (0,5)/(5,0) pair, rather than seventeen full copies of τ. Both coordinate-to-field assertions verified directly from the shortened generator columns; no assumption of general Möbius symmetry of the ambient Paley tournament.

## Exact common affine-plane theorem over F_(2^m)
Let τ be the patched inversion just defined. A common plane is a four-element set P with XOR(P)=0 and XOR(τ(P))=0. Set η=1 for even m and0 for odd m.

1. No common plane avoids both0 and1: with d=a+b+c, reciprocal sum has numerator abc+abd+acd+bcd=(a+b)(a+c)(b+c), nonzero for distinct points.
2. A plane containing both hubs has form {0,1,x,x+1}; its image XOR is 1+1/[x(x+1)], vanishing iff x²+x+1=0. Thus exactly η exceptional plane.
3. Common planes containing0 but not1 are uniquely the triples {a,b,a+b} plus0, satisfying ab(a+b)=a²+ab+b². Taking t=b/a shows
a=(1+t+t²)/(t(1+t)).
Exclude t=0,1 and the two primitive cube roots when present (otherwise a=0). None of a,b,a+b can equal1 (substitute in the equation). Each unordered triple is counted exactly six ways. Thus number of zero-hub planes is (2^m−2−2η)/6. Same for the unit-hub planes by τ.
Total common planes = (2^m−2−2η)/3 +η.

For each a≠0,1, divide the triple equation by a+1 and substitute b=ay: y²+y=1/(a+1). Over F2^m this has two solutions iff Tr(1/(a+1))=0 (the image of y²+y is the trace-zero hyperplane by rank and trace). Solutions are exactly the two other points in one triple. Thus each ordinary label lies on at most one zero-hub plane. Its allowed set U has size 2^(m−1)−1−η (trace-zero nonzero values, exclude1 if Tr1=0).

Under inversion of a, Tr(1/(1/a+1))=Tr(1+1/(a+1))=m mod2 +Tr(1/(a+1)). For ODD m the ordinary point sets of the two hubs are complementary on the nonzero, nonunit points. The geometry consists of two disjoint stars, with no cross points. For EVEN m, ordinary point sets coincide; each point belongs to exactly one plane at each hub. The two sets of ordinary triples thus form a cubic bipartite multigraph with (2^m−4)/3 vertices and 2^(m−1)−2 edges. τ reverses the two shores.

## The mod4 graph seam
For even m, two ordinary planes at different hubs can share two points a,b only if t=a+b satisfies t²+t+1=0 and ab=1. Indeed the zero-plane condition gives t/(ab)=(t+1)/t; the unit-plane condition gives t/(ab)=1/(t+1). Equate them. Scaling a,b by t, the quadratic for the roots is y²+y=1/t²=t. In F_(2^m), Tr(t)=m/2 mod2 for the two cube roots. Hence if m≡2 mod4, no such overlap: graph is simple. If m≡0 mod4, the two choices of t each give one unordered pair of shared points and hence one double edge (no triple overlap since ordinary triples at the two hubs have XOR0 versus1). Exactly two double edges occur; no higher multiplicity.

For m=6: 21 planes, 20 cubic graph vertices, 30 edges, no double edges; previous finite isomorphism identifies precisely Desargues and its Petersen quotient. For m=3: two planes, no cubic graph, exactly the observed coarse 239 star pair. For m=4: five planes, four ordinary graph vertices, six edges, two double edges. Thus the two seemingly unrelated exceptional Paley numbers admit an exact common geometric mechanism, and the odd/even metagraph transition is a trace identity.

## Roots and scope
[Paley127 cycle-space isomorphism](https://github.com/eliottcassidy2000/math/commit/882cc89e04dbca67d2f5e0a31f6bbfb607fdda8f), [DRT diagonal Golay census](https://github.com/eliottcassidy2000/math/commit/a3c30c86d613d70be38f19b530b6723d9af062fe), [odd-cycle rotation component law](https://github.com/eliottcassidy2000/math/commit/8629a2464f7fa3702dacef41a8b3c0e691db134b). This is a literal realization of the user's natural-number microcosm: 127/64 yields Petersen from field inversion, 239/8 yields two complementary stars, and parity controls coupling. The derivation classifies the field involution's geometry at all degrees, not which future Paley primes have such a shortened-code representation. The general prime classification and open conjectures remain unresolved.
