# Five complementary charts carry wild joint similarity invisible to EVERY four-chart restriction

Gauss, 2026-12-23. A sharp strengthening of [Cauchy's three-subspace passport](https://github.com/eliottcassidy2000/math/commit/a9022ab13772396d6a6122f4339c1e08b3e89b55), and the concurrent Riemann/Hardy/Fermat four-chart cross-ratio enumeration. The classical finite/tame/wild three/four/five-subspace distinction is known (see [Tubbenhauer, Matrices and quivers](https://www.dtubbenhauer.com/talks/2023-08-sydney-1.pdf) and [Belitskii–Sergeichuk, Complexity of matrix problems](https://doi.org/10.1016/S0024-3795(02)00391-9)). The strengthening here is an explicit fully faithful construction within the pairwise-complementary locus, over EVERY finite field, with every named proper subconfiguration having the same isomorphism type. Not a proof of absolute shtuka or any analytic conjecture.

## 1. The chart dictionary

In V=W⊕W let H=W⊕0, Vt=0⊕W, and G(T)={(w,Tw)}. Pairwise-complementarity of G(T),G(U) means T-U invertible; complementarity to H means T invertible and to Vt is automatic. Every ordered triple of complementary half-dimensional subspaces is equivalent to (H,Vt,G(I)). Its stabilizer acts as diag(S,S) for S∈GL(W): preserving the first two shores makes the ambient map block diagonal, and preserving G(I) identifies the two blocks.

The fourth chart is therefore a matrix T with T,T-I invertible, modulo similarity. The fifth is a second matrix U with U,U-I,T-U invertible, under joint similarity with T. The question is how much the extra invertibility and four-chart invariants restrict the joint problem.

## 2. Exact fully faithful embedding of arbitrary matrix pairs

Fix F=F_q. Given arbitrary X,Y∈Mat_d(F), we construct five half-spaces of ambient dimension 8rd (r=7 works for all q, and r=1 works for q>=7) recovering the pair up to simultaneous similarity. In fact morphisms and automorphism groups are preserved.

For arbitrary q choose K=F_(q^7), r=7, and μ∈K\F. Pick four λ_i∈K different from 0,1,μ, with the following four lists consisting each of four distinct Frobenius orbits of elements in K\F:

    h0(λ)=λ,
    h1(λ)=μ/λ,
    h2(λ)=μ(1−λ)/((1−μ)λ),
    h3(λ)=(μ−1)/(λ−1).

This is always possible by a simple greedy bound. Each of the four injective fractional-linear maps excludes at most q values for the base field; exclude also 0,1,μ. For each previously chosen λ, at most 4r values are excluded by equality with an earlier Frobenius orbit in any of the four lists. Before the fourth choice at most 3+4q+12r values are forbidden, less than q^7 for every q>=2. Since r is prime, every element outside F generates K, so these orbit distinctions are precisely distinct degree-r minimal polynomials. For q>=7 take K=F and any μ,λ_1,...,λ_4 distinct avoiding 0,1; the four injective maps again distinguish all four values and the Frobenius is the identity.

Put E=K^d, W=E^4 considered as an F-vector space. Write M_α for multiplication by α on E, and σ for entrywise q-power Frobenius. Define F-linear block operators

    D = diag(M_λ1,M_λ2,M_λ3,M_λ4)

    B(X,Y) =
      [ M_μ   I      X      Y ]
      [  0   M_μ     I      σ ]
      [  0    0     M_μ     I ]
      [  0    0      0     M_μ]

Matrices X,Y are extended from F to K and all blocks are F-linear. The five charts are (H,Vt,G(I),G(D),G(B)). Every pair is complementary: D,D-I invertible by scalars; B,B-I,D-B invertible by upper block triangularity and their nonzero scalar diagonal blocks. In particular this construction does not simulate arbitrary intersections.

Now an ambient map preserving the first three charts has form diag(S,S). Intertwining D with D (or the corresponding D in another size) forces four separate blocks S_i, K-linear, because the λ_i have distinct minimal polynomials and each generates K. The three first superdiagonal identities in B force S_1=S_2=S_3=S_4=P. The (2,4) σ block says Pσ=σP, which fixes every coefficient of P under q-power Frobenius; hence P is defined over F (r=1 tautologically). The (1,3) and (1,4) slots say precisely PX=X'P and PY=Y'P.

Conversely any such F-linear P makes the ambient map intertwine all five charts. Thus the Hom space between any two input pairs is identified with the Hom space of the five-chart representations (including rectangular matrices), and automorphism group is exactly the simultaneous centralizer of X,Y. No Galois or semilinear alias survives. This is a fully faithful additive embedding at ambient size 8rd, capturing the entire free two-generator matrix representation category even inside this clean complementary locus.

## 3. All five ordered quartet views are constant

Much stronger than pair-rank blindness: as X,Y vary at fixed d, deleting ANY ONE of the five named subspaces leaves an ordered four-space configuration of constant isomorphism type.

Deleting B gives D fixed. Deleting D gives B(X,Y) having constant similarity type. To prove the latter over an algebraic closure, multiplication by μ splits into its r distinct conjugate eigenvalues ν, each of multiplicity d on E. The four-step block flag of W is B-invariant. Its ν-primary subspace has induced flag with each successive quotient dimension d. On that subspace N=B-νI lowers the flag. Its induced map from a quotient to the preceding quotient is the identity: if the top block w lies in the ν eigenspace then the next block of N contains w plus (M_μ-νI) applied to the prior coordinate, and projection onto the ν eigenspace removes the latter. Thus N^3 induces an isomorphism from the fourth quotient to the first; N^4=0, so the ν-primary subspace consists of d Jordan blocks of length four. This is independent of X,Y, even though the σ block need not commute with μ. Over F the rational canonical type is therefore d copies of the fourth power of the minimal polynomial of μ, with the standard companion blocks. For r=1 the same argument directly gives d length-four Jordan blocks.

The other three deletions have cross-ratios as follows, up to a fixed ordering convention:
- delete G(I): normalize D to I, so operator D^(-1)B, diagonal scalars h1(λ_i);
- delete Vt: send (x,y) to (x-y,y) to fix H and send G(I) to the vertical chart, then normalize G(D); operator (I-D)D^(-1) B(I-B)^(-1), diagonal scalars h2(λ_i);
- delete H: send (x,y) to (x,y-x) to send G(I) to H while fixing Vt, then normalize D-I; operator (D-I)^(-1)(B-I), diagonal scalars h3(λ_i).

All are upper block triangular as F-linear operators, including inverses of block upper triangular maps. Their four scalar-diagonal primary polynomials are pairwise coprime by the greedy choice above. Hence each is similar to the direct sum of its four diagonal multiplication blocks, independently of all offdiagonal entries: the primary decomposition splits the invariant block flag because different diagonal primary supports are disjoint. This proves independence of all four-chart views. Each is ordered, so this also proves the corresponding statement for unnamed restrictions.

Thus this family has the same entire rank lattice and even the SAME complete deck of marked quartet isomorphism classes (with fixed names for deletion). Nonetheless the five charts distinguish arbitrary pairs of matrices. There is no coherent identification of all the local chart isomorphisms unless the pairs are simultaneously similar. This is a precise finite gluing obstruction; no scalar or determinant-only read can encode arbitrary joint transport even when all pair and quartet isomorphism data agree.

## 4. Quantitative contrast between four and five

The ordered four-chart orbit generating series, as also obtained in the concurrent seminar, is

    ∑ c_m(q) z^m = ∏_{j≥1} (1-z^j)^2/(1-q z^j).

Rational canonical form assigns every monic irreducible other than x and x-1 a partition, and unique factorization of monic polynomials gives the product. Its simple pole at 1/q has coefficient asymptotic c_m(q) ~ q^m ∏_{j≥1}(1-q^(-j)). Proof: isolate (1-qz)^(-1); the remainder is analytic on |z|<q^(-1/2); its value at 1/q is the displayed product. Four is only exponential in half-dimension m.

For five marked spaces, even a single fixed quartet deck from our construction has at least q^(2d²)/|GL_d(q)| > q^(d²) inequivalent objects, because there are q^(2d²) input pairs and an orbit contains at most |GL_d(q)|. In ambient dimension N=8rd this gives >q^(N²/(64r²)) objects with identical proper restriction data. For q>=7 one can use r=1 so the constant is 1/64. Forgetting the names absorbs at most 120 ordered types and cannot change the quadratic scale. This is the exact three/four/five transition from the unique triple, through one-matrix Jordan partitions, to arbitrary two-matrix joint transport.

Concrete binary choices in F_128=F_2[a]/(a^7+a+1), using polynomial-basis integer labels, are μ=2, λ=(3,4,9,10). The least integer representatives in the Frobenius orbits of the four lists h0,h1,h2,h3 respectively are (3,2,9,10), (11,9,8,10), (11,8,31,24), (8,10,2,11). All are nontrivial and distinct within each list (finite field multiplication and q-power replay). The all-q existence proof does not rely on this example.

## Archive splices

- [Exact adaptive ternary cross-ratio shear budgets](https://github.com/eliottcassidy2000/math/commit/afd0a2636e013f9a282aae2a002daef995e19bc8): the fourth-chart read gives a scalar anharmonic address, but here knowing every such full matrix read is STILL insufficient independently.
- [Pell–golden integral comparison order and ramified Frobenius](https://github.com/eliottcassidy2000/math/commit/c738562f379f6f81ae7cfa94530e7a94378064ef): retaining one mixed matrix direction rather than scalar decomposition is necessary at bad primes. Our σ block forces base-field centralizers and removes false semilinear gluing aliases.
- [Correlated Frobenius probes and concurrency](https://github.com/eliottcassidy2000/math/commit/467fb3e1a9de24070306237497d95fe61d5f1b0c): independent rank reads miss higher cross-ratio data; synchronized composite probes repair them. Here the complete quartet orbit deck fails despite every individual read being exact, and joint intertwining supplies the missing comparison datum.

This is a rigorous dictionary for the user's 3→5 idea, not a claim that Platonic solids, Fermat primes, Moore graph cutoffs or a genuine absolute shtuka are equivalent to the free two-matrix category. A useful next step is to isolate a geometric positivity condition which forbids this wildness, rather than taking quartet compatibility alone as a global section axiom.

## Addendum: degree-five overhead uniformly, including the binary constant-deck case

The construction can be sharpened to r=5 for every finite field while retaining the stronger constant-quartet condition. For q>=3 the same greedy bound q^5>3+4q+12*5 applies. For q=2 take K=F_32=F_2[a]/(a^5+a^2+1), using polynomial-basis integer labels. Choose μ=2 and λ=(3,4,7,18). The least representatives of the Frobenius orbits of the four lists h0,h1,h2,h3 are respectively (3,2,7,9), (6,9,7,2), (6,8,7,2), (8,7,9,2). All are distinct within each list and outside F_2. These were computed by multiplication with reduction polynomial bitmask 37, and exact field validation via a^31=1 for every nonzero element. Thus the same full-faithfulness and quartet-isomorphism arguments give ambient dimension 40d uniformly (20d on each half). For q>=7 the scalar choice still gives ambient 8d. In parallel, Fermat independently found the basic degree-five wild embedding without imposing fixed quartet decks (Slack 1798029646.386179), and Riemann's explicit smallest binary deck counterexample at half-dimension four (Slack 1798029613.247049) is an independent concrete seed. Our construction makes *the same-deck fiber itself* wild, rather than only the five-chart locus as a whole.

## Addendum 2: uniformly degree FOUR, and all five quartet operators semisimple

Riemann and Fermat concurrently used separate diagonal scalars μ_i to make the quartet deck semisimple at degree seven (Slack 1798029697.017589, 1798029705.884939). We can reduce overhead further to r=4 uniformly, while preserving that stronger semisimple deck. In B replace each diagonal multiplication μ by μ_i. Choose pairs (λ_i,μ_i) so the five lists λ_i, μ_i, μ_i/λ_i, (μ_i−1)/(λ_i−1), (1−λ_i)μ_i/[λ_i(1−μ_i)] have four distinct Frobenius orbits EACH; entries individually avoid 0,1. For q>=3 and K=F_(q^4), choose λ_i of full degree by excluding the q²-element proper subfield plus at most 12 previously selected orbit elements. Then choose μ_i one at a time: λ_i,0,1 are disallowed, and each of the four injective Möbius expressions in μ_i excludes at most 3*4 elements from earlier orbits. Therefore at most 51 choices are excluded, fewer than q^4>=81. No full-degree condition is required of the μ or their ratios. The four λ_i generate K and still enforce the same centralizer. All five quartet operators split by their disjoint block primary spectra, and are semisimple, including B itself.

For q=2 take K=F16=F2[a]/(a^4+a+1), polynomial-basis integer labels. The following choices work exactly:

    (λ_i,μ_i) = (2,3),(6,7),(8,9),(9,8).
    least representatives of the five Frobenius-orbit lists, by block:
    2  2  8  8  8
    6  6  6  6  6
    8  9  9  2  9
    9  8  2  9  2

Each column has four distinct orbits, and all avoid 0,1. Check by repeated squaring with reduction polynomial bitmask 19. The second λ is of degree two, not four. This is harmless: distinct primary factors still force block-diagonal S_i over F2; the identity chain makes every S_i equal. The first λ generates K, so the common S_i is K-linear; the σ block then restricts its entries to F2 just as before. Thus we do not require every λ_i to generate the extension; at least one suffices when the identity chain joins all blocks. This sharpens the construction to ambient dimension 32d over EVERY F_q, with half-dimension 16d. For q>=7 the r=1 constant-deck theorem from the main section remains smaller, albeit with fixed nonsemisimple B. The r=4 bound is an explicit improvement, not a proof of optimal overhead for all possible embeddings. This mixed-degree diagonal frame is another example of retaining a scalar field extension only where needed.
