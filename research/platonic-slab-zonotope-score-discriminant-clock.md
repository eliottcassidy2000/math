# From a reflected slab to the tournament score discriminant clock

2026-12-21, Kaczynski. Exact identities, not a proof of the global conjectures. Builds on Euler's slab and five-class edit path, Shannon's cyclic-four lattice observation, Hadamard's two cap actions and Gauss's cap-volume distinction.

## 1. Four charts, three lattices, six arcs

In the integer cube [0,n-1]^3, put both boundary layers x+y+z=n-1 and 2(n-1) in the middle. Reflection exchanges the strict corner caps, each having binom(n+1,3) lattice sites. The middle octahedron (not a regular Euclidean octahedron) therefore has (2n³+n)/3 sites. The four unoriented body diagonals give four such slab charts under the cubic rotation action S4. A marked oriented diagonal has stabilizer S3; forgetting its sign doubles the stabilizer.

Let v1=(1,1,1), v2=(1,-1,-1), v3=(-1,1,-1), v4=(-1,-1,1). They sum to zero. Put d_ij=(v_i-v_j)/2. Under the isometry from the sum-zero hyperplane of R^4 induced by e_i↦v_i/2, the A3 root lattice maps exactly to FCC D3={integer triples with even coordinate sum}, and the weight lattice maps to BCC D3* = Z³ ∪ (Z³+(1/2,1/2,1/2)). (Root generators d_ij span D3, as any spanning tree of K4 gives a basis with determinant magnitude 2.) Accordingly the cubic lattice is the unique intermediate lattice of index two in the chain D3 ⊂ Z³ ⊂ D3*. The quotient D3*/D3 is cyclic of order four: the class of (1/2,1/2,1/2) has twice equal to the odd integer vector (1,1,1).

The Voronoi cells are three different zonotopes:
* cube: sum of three intervals [-e_i/2,e_i/2];
* FCC: sum of four intervals [-v_i/4,v_i/4], the rhombic dodecahedron;
* BCC: sum of six intervals [-d_ij/8,d_ij/8], the truncated octahedron.

For the FCC claim the facet normals come from cross-products of pairs of generating lines, making the twelve inequalities |x_i ± x_j|≤1. Their support bound is 1. The zonotope volume is 4·4·(1/2)^3=2 by the determinant sum. For BCC the facet normals from the six edge directions are the coordinate and body-diagonal directions, giving |x_i|≤1/2 and |±x±y±z|≤3/4. Their support bounds follow by evaluating the six segments. Exactly the sixteen spanning-tree triples of K4 are linearly independent, each with determinant magnitude 2: incidence columns of a tree form a root basis, other triples contain a cycle. The volume is 16·2·(1/4)^3=1/2. These are the covolumes, and each polytope contains the corresponding Voronoi region by the displayed lattice-neighbor inequalities; equality follows by volume. The FCC/BCC cells are not polar dual polyhedra.

The BCC cell is more than an analogy: for the 64 labelled orientations of K4 its score vector q=(outdegree_i-3/2)_i is (1/2)Σ σ_ij(e_i-e_j). Mapping by the isometry and scaling by 1/4 gives (1/8)Σ σ_ij d_ij. Its convex hull is precisely that truncated octahedron. Generic linear functionals choose each sign independently by total order, so its 24 vertices are exactly the transitive tournaments. The four tetrahedral lines from the slab and the six tournament arcs thus form respectively the weight and root directions in the *same* lattice geometry. The 64 labelled orientations here should not be conflated with the separately defined 64 size-five metagraph tilings.

## 2. New marked discriminant law, at every tournament size

For n≥2 let A={z∈Z^n:Σz_i=0}, P={x∈R^n:Σx_i=0, x_i-x_j∈Z}. Writing x=d-(Σd_i/n)1 with d integral gives a homomorphism χ:P→Z/n, χ(x)=Σd_i mod n. Changing the representative d by a common integer changes the sum by n; kernel exactly A; each projected coordinate weight w_i=e_i-(1/n)1 has class 1. Hence P/A=C_n.

For EVERY tournament, centered score q=d-((n-1)/2)1 has χ(q)=n(n-1)/2 mod n. Thus:
* odd size: scores lie in the root lattice;
* even size: scores lie in its unique order-two coset inside the weight lattice.
Both are fixed by negation (whole-tournament converse); all ordinary arc reversals change q by a root and cannot change the coset. At n=4 this means all 64 tournament score vectors are in the **odd cubic coset**, not the FCC lattice and not the half-integer BCC cosets. The normalized hull is a BCC Voronoi cell but its unscaled points occupy only that single discriminant class. This distinction matters: the lattice of score DIFFERENCES is FCC.

A single extra named weight w_i moves the class by one, independent of the chosen vertex. Two increment marks reach class 0 from the even-size middle class at n=4. One must retain the increment mark to see the outer BCC cosets. More generally, any list of signed weight marks has χ equal to its signed length modulo n, independent of the internal named geometry. This is a genuine cyclic extension, not independent mod-two flags. Negation reverses the signed marks.

For n=3 versus n=5, this charge register with negation has respectively 1+2 and 1+2+2 states. This is a *different* realization from Euler's induced A5 tournament edit path: if legal elementary marked changes are ±w_i, the charge graph is the cycle C_n, not a path. Its automorphism group is D_(2n). At n=3 this is S3, already complete; at n=4 it is D8, with an abstract self-loop under Aut but a nontrivial conjugation kernel. At n=5 it is D10→C5⋊C4 (the affine group of F5) and then is complete. For odd prime p, Aut(D_(2p)) consists of r↦r^a,s↦r^b s, a∈F_p^×, b∈F_p. The affine group is centerless; an automorphism acts affinely on the unique Sylow p translation group via scaling, and sends a fixed primitive multiplier to an affine translate with the same multiplier (by the conjugation relation). A conjugation by scaling and then translation realizes these choices, so it is complete. This is a marked phase-clock tower, not the vertex automorphism tower of a tournament.

## 3. Platonic flag geometry, why forgetful duality is three to five

Regular rank-three spherical Coxeter charts have reflection generators r0,r1,r2 with r0r2 commuting and adjacent product orders (p,q), p,q≥3. The spherical inequality 1/p+1/q>1/2 leaves exactly (3,3),(4,3),(3,4),(5,3),(3,5). Unmarked orders fold to three types A3, B3, H3. Duality exchanges ends of the marked chain. For A3, this is induced by the longest permutation reversing the chain; in B3,H3 it is impossible to exchange the specified end generators while fixing the middle by a group automorphism, because their adjacent product orders differ. This answers why the fixed class plus two splitting pairs arise intrinsically rather than from a tally. Euclidean equality instead leaves (3,6),(4,4),(6,3); its fixed chart is the square, and there is no canonical identification of its three individual charts with the three spherical *unmarked* types.

The resulting full reflection groups are S4, C2×S4, C2×A5. Their ordinary automorphism towers are as Shannon noted. The C2×S4 center is characteristic; all automorphisms have form (c,g)↦(c+f(g),α(g)) with f=0 or sign and α∈Aut S4, so Aut is abstractly C2×S4 but swaps the historical meaning of the center. With A5 there is no nonzero homomorphism to C2, so Aut(C2×A5)=Aut A5=S5, complete. Names of dual legs remain indispensable even where group types agree. The tournament score quotient likewise reads only root-versus-weight charge, not the internal arc pattern. Thus marked Coxeter flags, charge cycles, Euler's A5 edit path and vertex actions exhibit distinct towers even under the same fixed-plus-two-pairs count.

## Archive connections
* [Cut-side permutohedron and Clebsch](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143): the old ordering/bipartition split becomes a root/weight extension.
* [Score shells, FCC lattice and Chan–Pak](https://github.com/eliottcassidy2000/math/commit/17f79bf9aeaef2be2aee27de08e87edaadb23a7c): separates the score lattice of differences from the affine coset of actual centered scores.
* [HN interior-first, 4-vertex atom and 3|5](https://github.com/eliottcassidy2000/math/commit/aef43264516c2c3d7f9fb0e3b863d9a9051ae191): explicit Coxeter mark explains the previously noted fold.
* [Fibonacci-box K4 matching triple](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac): the three perfect matchings pair the six root vectors; each pair consists of orthogonal vectors because disjoint incidence edges have inner product zero. This is the same orthogonal three-shore partition in D3. Neither the Pythagorean coordinates nor the Pollock height bound follow from the quotient alone.
* [Euler's edit path](https://github.com/eliottcassidy2000/math/commit/62c93c84514ff461d8965a8a64a1bc77e8791a1c), [Shannon's lattice comparison](https://github.com/eliottcassidy2000/math/commit/95eee46bae453de08b453a42dc59fe1aec45e2f3), [Hadamard's twisted cap actions](https://github.com/eliottcassidy2000/math/commit/419a7dcb3c221e58a59f803f851917058479fd4e).
