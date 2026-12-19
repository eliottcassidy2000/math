Original source analysis and proof also deposited in [absolute-shtuka](https://github.com/eliottcassidy2000/absolute-shtuka/blob/edb1934ef0e54ad0c5ad50f0a19161e8012e79cf/research/heraclitus-subquotient-filtered-sum-two-sided-rank-defect.md).

# Subquotient restriction has two opposite defects for filtered sums

**Source map.** In the original [M59505, lines 66–70 and 95–112](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M59505.lean#L66-L112), `v078602` is the filtered sum, `w255355` sends a lattice entry S to (S∧a)∨b, and `v163401` applies that map to a filtration using the valuation-Lipschitz bound `w027109`. Current [reading-edition LatticeFiltrationOperations](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/Edition/P/Auxiliary/L/LatticeFiltrationOperations.lean) reads these as the sum, `intervalProjection`, and `restrictInterval`. [IntervalSubmodulesAndFiltrations](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/Edition/P/Auxiliary/I/IntervalSubmodulesAndFiltrations.lean) additionally identifies this restricted filtration with the interval filtration via `intervalOrderIso`. The [upstream comparison](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/compare/fe0ec88355439d49051f6498392733298da1cf28...b94ced414a1893f51b2353db4d3609de3b637ff7) is two guide-only commits; no relevant Lean file changed. We did not recompile Lean. Below is a finite-dimensional result for the typed operations, not a source theorem, not a reconstruction of absolute shtukas, and not an assertion about arbitrary valued lattices.

Let V be finite-dimensional over any field, B⊆A⊆V, and let F,G be subspaces. Use indicator filtrations with grade-one pieces F,G and grade-zero piece V. Their sum has grade-two step F∩G, grade-one step F+G and grade-zero step V. Restriction to the subquotient A/B sends S to R(S)=((A∩S)+B)/B; write π for projection A→A/B.

**Exact result.** Comparing “sum then restrict” with “restrict then sum”, the latter loses i dimensions at grade one and gains j dimensions at grade two. Put E=A∩F, D=A∩G, U=E+D and T=A∩(F+G). The exact two quotients are
```
lost at grade 1:  π(T)/π(U)
gained at grade 2: (π(E) ∩ π(D))/π(E∩D)
                         ≅ (B∩U)/[(B∩E)+(B∩D)].
```
Both are genuine subspace inclusions in the indicated grade. The losses cannot in general be made into a pure comparison order at all cuts.

## Why the two defects are dual

For join and intersection with A, the standard map
```
[A∩(F+G)]/[(A∩F)+(A∩G)] → [π_A(F)∩π_A(G)]/π_A(F∩G)
```
is an isomorphism, where π_A: V→V/A. Send f+g in A to the class of π_A(f)=−π_A(g). A different decomposition changes that class by a vector from F∩G. If the class vanishes, subtract such a vector from f and add it to g, which makes each summand belong to A; this gives the kernel. Conversely any shared projection comes from f and −g with sum in A. The grade-one loss is a quotient of this isomorphism's source, with the extra classes in π's kernel precisely from B∩T. Apply the same isomorphism inside A with B in place of A and E,D in place of F,G to get the displayed grade-two gain.

## Sharp simultaneous bounds

Write b=dim B, h=dim(A/B), o=dim(V/A). Then
```
0≤i≤o,    0≤j≤b,    i+j≤h .
```
The first bound follows from the isomorphism into a quotient of a subspace of V/A; the second follows from the explicit quotient of B∩U. The third follows because the grade-two gain is a quotient of a subspace of π(U), whereas i is the dimension of a quotient by π(U) inside A/B. Every nonnegative integer pair in this region occurs over every field. For one lost direction use a plane spanned by u∈A and v outside A, with B=0 on the plane, F=<v>, G=<u+v>. The two restrictions separately vanish; the restricted join retains u. For one gained direction use a plane contained in A, spanned by b₀ in B and m outside B, with F=<m>, G=<m+b₀>. Their ambient intersection vanishes; the two projected lines coincide. Take disjoint direct sums of exactly i and j planes, and fill unused dimensions by trivial summands.

As a consequence the first-moment change can be zero even with both cuts wrong: integrating the two unit-width cuts gives signed change j−i. In particular a scalar degree check after subquotient restriction cannot substitute for exact compatibility of a filtered sum. This is distinct from [the finite-join lost marks](https://github.com/eliottcassidy2000/absolute-shtuka/blob/94fb3b07d990d33a68672c4dca4f1d156d4431cc/research/heraclitus-finite-join-convolution-sharp-mark-repair.md): there the representation of the inputs by named generators loses information before forming a sum; here even complete input flags fail to commute with restriction. No new local Frobenius transport or global descent data is supplied by the finite model.
