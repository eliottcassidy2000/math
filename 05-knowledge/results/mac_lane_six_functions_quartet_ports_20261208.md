# Four slots, five bracketings, six face tests, and six functors

This merges the [physical quartet pentagons](four_vertex_pentagon_quartet_atlas_20261206/NEMENYI-COHERENCE.md), [strict tournament path flattening](chanpak_pentagon_run_factorial_20261208/README.md), [acyclic marked path gluing](recovered_bridges_hamiltonian_precedence_20261208.md), and [the Artin shtuka test sector](gestalten_absolute_artin_shtuka_first_sector_20261208.md). The exact claim is not that there is an equivalence of the six functors with six tournament arcs. There are four separable tests: reassociation, base change, symmetry, and transport around marked returns.

## 1. A finite six-operations model on marked tournament paths

For a finite set X of interfaces let \(D(X)=\mathrm{Vect}_k^X\). For \(f:X\to Y\), the adjoint pairs \(f^*\dashv f_*\), \(f_!\dashv f^!\), and \(-\otimes U\dashv\underline{\mathrm{Hom}}(U,-)\) are respectively reindexing/fiberwise products, fiberwise sums/reindexing, and pointwise tensor/Hom. In this finite model \(f_!=f_*\), \(f^!=f^*\); it does not test the distinctions that appear for general stacks, open supports, or dualizing complexes. Its value is that it tests the actual comparison maps. Under a cartesian square the base-change isomorphism matches the *same indexing fiber*, and the projection formula follows by distributing tensor over the direct sum after pulling back the external factor.

For a correspondence \(X\leftarrow P\to Y\), take the kernel with basis the elements of P; the functor is right pushforward after left pullback. In a tournament chart P can consist of marked local path records. Composition uses fiber products over separation marks. For four consecutive correspondences the two sides of the pentagon simply send the nested tuples to the same flat compatible 4-tuple. In real six-functor formalisms this correspondence-composition step uses Beck–Chevalley; see [Scholze, Lecture II](https://people.mpim-bonn.mpg.de/scholze/SixFunctors.pdf#page=17). Path adjacency and extendibility must be encoded in the records or their compatibility rule before this construction is used; an arbitrary cyclic cover of tournament cards does not become globally legal by reassociating it.

**Exact separation: pentagon can commute after a base-change mistake.** Let P,Q be the path sets of two directed triangles sharing an arc \(u\to v\). Mark the induced order on \(\{u,v\}\), which can be either order because the vertices need not be consecutive in a local path. Each triangle has two \(uv\) paths and one \(vu\) path. The true fiber product over the two-mark set I has \(2\cdot2+1\cdot1=5\) records. Over the collapsed one-point interface it has 9. The comparison from the actual five-record square to the coarsened would-be pullback is inclusion, with four missing mixed records. On vector spaces the base-change comparison fails with dimensions 5 versus 9, although all bracketings of the *wrong* unmarked product still agree. More generally a quotient \(q:I\to J\) loses exactly the cross-fiber sum
\[
 |P\times_J Q|-|P\times_I Q|
 =\sum_{\substack{i\ne i'\\q(i)=q(i')}} |P_i||Q_{i'}|.
\]
It is invisible to a fixed pair of testers iff this sum is zero. Testing all finite kernels catches every noninjective quotient (use named singleton testers at a merged pair). This converts the old “don't throw away the marks” admonition into an exact six-operations failure.

## 2. The exact K4 action on three adjunction pairs

Four vertices have six edges, canonically partitioned as the three opposite pairs
\[
 A=12|34,\quad B=13|24,\quad C=14|23.
\]
There is a natural quotient \(S_4\to S_3\) on these pair names, with Klein four kernel. Use them as a *wiring* for the three adjunction pairs, not as an identification of arrows with the functors themselves. The prior native pentagon has slot return \(g=(1\,2\,4\,3)\). On opposite pair names it exchanges A and B, fixing C. But \(g^2=(1\,4)(2\,3)\) is nontrivial: it exchanges the two named edges inside each of A and B, and reverses each directed edge in C while fixing its underlying edge. Thus keeping only the three adjunction-pair labels sees return at **two circuits**, not the actual four. One marked directed edge 1→4 in the fixed C pair detects the loss: after two circuits it reads 4→1. This is a group action on slot labels; it is not a claim of an involutive automorphism of a tournament, nor does it permute actual sheaf operations automatically.

The coherent marked path associator from the earlier construction is a different operation from this four-cycle return. A change of chart conjugates g; it cannot make g equal to the identity. It is legitimate to carry g as a separate transport, provided it is not declared to be the filled Mac Lane pentagon.

## 3. Why exactly six pentagon faces appear one level up

Use \(K_n\) for the associahedron on n ordered inputs (not for a complete graph in this section). On four inputs it is the single Mac Lane pentagon. On five inputs it has 14 vertices (Catalan count) and 21 edges (three rotations at a fully binary tree). Its facets are proper consecutive subwords of lengths 2,3,4. The four length-2 and two length-4 facets are pentagons, and the three length-3 facets are squares for independent binary rebracketings. This proves **six pentagon tests and three interchange tests** at the next level. The six **faces** are not the six **functors**.

**Propagation law.** For any group-valued invertible transports on the edges of this five-input polyhedron, if the three squares and five pentagons are flat, the remaining pentagon is flat too. The other eight faces form a disk; its boundary has identity return by cancellation or by the edge-path presentation of its fundamental group. In an abelian phase group the sum of all boundary-oriented face defects is zero, so the six pentagon defects sum to zero when the squares are flat. A single nonzero defect is forbidden. Two opposite defects are possible: assign a nonidentity return to one edge shared by two pentagons and identity to the rest. Such an edge exists (there are nine): the three length-3 facets are pairwise disjoint, so the twelve square edges have a pentagon on their other side, leaving nine pentagon–pentagon edges.

On six inputs \(K_6\) has 42 vertices, 84 edges, and 14 facets, seven \(K_5\)'s and seven \(K_4\times K_3\)'s (subword lengths 2 and 5 vs 3 and 4). Its 56 two-faces split exactly 28 pentagons and 28 squares: each two-face belongs to two facets, and the facet inventories are (6,3) and (2,5). The older [six-vertex tournament example](reflexive_determinant_tournament_geometry_20261207/README.md) with quadratic response agreeing but 17 versus 13 Hamilton paths is another instance of a lossy view at this order, not a match between associahedron face counts and tournament classes.

A normalized scalar version uses a 3-cochain \(\omega(a,b,c)\) on a group of grades; the four-input pentagon ratio is
\[
 D(a,b,c,d)=
 \frac{\omega(b,c,d)\omega(a,b+c,d)\omega(a,b,c)}
 {\omega(a+b,c,d)\omega(a,b,c+d)}.
\]
For five inputs the six terms of \(\delta D=1\) are exactly the two outer deletions and four adjacent mergers. This is the scalar six-face law \(\delta^2=1\); square interchanges commute. It identifies where the six comes from, rather than assuming every six-element list is the same.

## 4. A pentagon that is flat but cannot be symmetric: the 2/4/8 test

Over \(\mathbb C\) take the category of \(\mathbb Z/2\)-graded vector spaces with the usual graded tensor on objects, and on homogeneous grades let the normalized proposed associator be \(\omega(a,b,c)=z^{abc}\). On the all-odd 4-tuple the defect is \(D=z^2\); on all other tuples it is 1. The Fourier line of the native quartet's order-four return can see the primitive phase \(i\); to encode that *as this scalar pentagon defect* would require \(z^2=i\), an eighth-root phase, not a fourth-root phase. The native quartet and this parity-cochain model are distinct; this is an exact constraint on mapping its marked primitive phase to the scalar model.

If \(z=-1\), every pentagon now commutes. This associator is not a gauge choice: every normalized 2-cochain changes \(\omega(1,1,1)\) by 1. A braided hexagon on three odd lines forces the odd–odd exchange c to satisfy \(c^2=z=-1\) (the exchange with the even unit is 1). Thus \(c=\pm i\) is allowed for braiding, but a *symmetric* braiding would require \(c^2=1\), impossible. Therefore **even full pentagon coherence, not just a single checked face, plus all unchanged underlying dimensions, does not give the symmetric tensor input to a six-functor formalism**. This is the parity-level algebraic counterpart of keeping the order-four slot detector; it is not an assertion that the tournament's native associator is a semion category. See [Etingof–Gelaki–Nikshych–Ostrik, Tensor Categories](https://math.mit.edu/~etingof/tenscat.pdf) for the associator/hexagon formalism.

## 5. Applying the tests back to the Artin Gestalt

Over the inertia group I, the routines for \(BI\to *\) in characteristic-zero representation coefficients form a useful next control. Pullback takes a vector space to trivial action, pushforward is invariants, and finite pushforward by coinvariants is canonically identified with invariants via averaging. The projection formula with a **pulled-back** W is valid:
\[
 (V\otimes f^*W)^I \cong V^I\otimes W.
\]
It does not assert \( (V\otimes Z)^I\cong V^I\otimes Z^I\) for two general I-representations. A ramified quadratic sign character has no invariants, but its tensor square has one. This does not violate coherence or the actual projection formula. It is a type error to substitute an Euler readout for the coefficient object. This precisely parallels the 5-versus-9 marked triangle fiber: retain the carrier and overlap maps when passing to the next operation.

A concrete comparison plan for the absolute Artin sector is thus: transport the full étale descent torsor in each of the four bracketings; check actual cartesian squares at each good stratum and at the inertia boundary; use genuinely symmetric tensor exchanges; finally read the separate Frobenius return on that same fiber. The four checks can fail independently in the examples above. They neither give a full Gestalten descent theorem nor turn the local Euler trace into a global Weil positivity statement.
