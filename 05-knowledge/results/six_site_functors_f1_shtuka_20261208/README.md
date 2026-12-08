# Six operations on the six-vertex tournament metagraph

This is a literal finite-groupoid test of the [absolute-shtuka comparison charts](../absolute_shtuka_first_charts_20261208/README.md) and of the [older order-six parity ledger](https://github.com/eliottcassidy2000/math/commit/ec95fe991aa4f199afad6d4f49781461e16622b0). It borrows the architecture of [Scholze's six operations](https://people.mpim-bonn.mpg.de/scholze/SixFunctors.pdf) and his Čech comparison idea in [Gestalten, Lecture XIII](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf), but is not a motivic six-functor formalism. Six vertices is where we run the test, not why there are six operations.

## The atlas, the move, and the six operations

Let \(X\) be the groupoid of six-vertex tournaments, allowing both labelled isomorphisms and converse isomorphisms (retain the parity of the isomorphism). Let \(P\) be the discrete set of Hamiltonian-framed presentations, using the frame to order the sites. The five spine edges are fixed, giving \(P=\mathbb F_2^{10}\). Reflection \(r\) reverses the frame and takes converse; the free coordinates have two fixed sites and four transposed pairs. Put \(F=[P/C_2]\) using that action. The map \(f:F\to X\) forgets the frame. It is a representable finite covering: an ordinary automorphism fixing a Hamiltonian order is the identity, and in the converse parity the unique permutation reversing that order is the only possible stabilizer. The stabilizer of a frame is thus trivial or \(C_2\), and injects into the stabilizer of the unframed object. Its actual fiber over \(T\) is the set of directed Hamiltonian paths. Reversing all nonspine bits is an involution \(c\) commuting with \(r\). The **marked** metagraph move is the span
\[
 X\xleftarrow{f}F\xrightarrow{f\circ c}X.
\]
Blue presentations are the \(r\)-fixed frames. The underlying isomorphism classes and their edge counts are shadows of this span.

For a finite groupoid \(Y\), take coefficients \(\operatorname{Fun}(Y,D(R))\) for a commutative ring \(R\). The six operations here have explicit meanings: pointwise tensor and internal Hom, pullback by precomposition, \(f_!\) and \(f_*\) as left and right Kan extension, and \(f^!=f^*\) for this Kan-extension choice of exceptional pushforward. Pointwise Kan extensions along homotopy fibers give base change on homotopy pullback squares, and tensor commuting with colimits gives the \(f_!\) projection formula. For the representable finite coverings \(f,f\circ c\), the fibers are discrete finite sets, so \(f_!\simeq f_*\) by the finite biproduct, even integrally.

Composition of the metagraph spans is by homotopy pullback, not by just drawing another edge between the coarse endpoints. For example the move reverses under exchanging the two legs. In numerical groupoid cardinality, if \(a_{xy}\) is the number of paths on a representative of \(x\) whose flip lands at \(y\), then
\[
 a_{xy}/|G_x|=a_{yx}/|G_y|.
\]
These are the masses of the two equivalent oriented move fibers, where \(G_x\) is the stabilizer of the merged class. So the marked transfer has exact weighted detailed balance. The identity \(c^2=1\) does **not** assert that the pushed-forward transfer is involutive: composition forgets the first frame and allows a different second frame. A hypothetical prime return that is only a constant unipotent shear on this whole connected move graph cannot vary from node to node while commuting with every marked transport in the same frame. It must move the comparison chart or keep additional boundary data.

## Three quotient tests, three different obstructions

Pass \(X\) to its discrete coarse set of merged classes. At a node the fiber is \(BG_x\), not a singleton: its pushforwards are the derived coinvariants and invariants. Their canonical norm comparison has Tate cofiber; compare [Nikolaus–Scholze, §I.1](https://people.mpim-bonn.mpg.de/scholze/CyclotomicSpectra.pdf). On the trivial module the degree-zero norm is multiplication by \(|G_x|\). The exact six-site inventory is:

| Ordinary automorphism order | Ordinary classes | Self-converse classes | Non-self-converse merged nodes |
|---:|---:|---:|---:|
| 1 | 41 | 9 | 16 |
| 3 | 12 | 2 | 5 |
| 5 | 2 | 0 | 1 |
| 9 | 1 | 1 | 0 |

A self-converse node doubles the order in the merged groupoid. Thus the merged coarse projection is ambidextrous for all linear coefficients exactly when 2, 3, and 5 are units. Sufficiency is averaging by the group order; necessity already follows from degree zero on trivial coefficients. The framing projection itself needs none of these inversions.

Now test the **actual framed path module** \(f_!R\), not arbitrary coefficients on an unmarked node. Its \(G_x\)-module splits into permutation summands induced from the stabilizers of frames. Each is induced from the trivial group or \(C_2\). By Shapiro, the Tate obstruction is exactly one summand \(R^{tC_2}\) per blue frame orbit, and there is **no odd-prime obstruction** on this module. At characteristic 2 each blue orbit contributes one copy of the coefficient field in every Tate degree, by the periodic \(C_2\) resolution. There are \(2^{2+4}=64\) such orbits: 51 on the ordinary-rigid self-converse nodes, 12 on the order-3 nodes, and 1 on the order-9 node. The unsigned quotient forgets these distinguished Tate summands. Conversely, replacing the full coefficient system by the framed module discards the 3- and 5-primary inertia of the unmarked nodes. Which loss occurs depends on **which object is pushed forward**.

## The field-with-one-element boundary and the comparison nerve

In the elementary pointed-set model of \(\mathbb F_1\) linearization (not an identification of all \(\mathbb F_1\)-geometries; contrast [Deitmar's monoid schemes](https://arxiv.org/abs/math/0608179)), finite free linearization adjoins addition. On a two-point fiber the norm analogue from a wedge of two pointed two-element sets to their product goes from 3 elements to 4, and is not an isomorphism. Linearized over \(R\), the corresponding finite direct sum and product coincide. Thus the pointed-set layer preserves incidence and ordered transport but not additive ambidexterity. Inertia is a separate loss: even after linearization, coarse quotient norms can fail as above. These are two distinct missing pieces of a field-with-one-element cartoon.

There is a small concrete comparison atlas: take the discrete \(P\to X\) before quotienting by reflection. It is a surjective finite cover; all tournaments have a Hamiltonian path. Effective groupoid descent recovers \(X\) from its Čech nerve. At the first overlap \(P\times_X P\), an element is a pair of frames **plus a comparison isomorphism**, even between two frames mapping to the same coarse node. If a coarse node has \(M_x\) frames and stabilizer order \(|G_x|\), that overlap contributes \(M_x^2|G_x|\) elements. At six there are **59392** such overlap elements, versus **48724** ordered pairs if the comparison itself is erased. The finite experiment also finds that all 34 merged nodes are connected under full flips, and the 12 blue nodes are connected by blue flips alone; black flips have component sizes \(1,1,32\). These figures are furnished by the replay. This is a tangible example of why a Čech comparison must remember the isomorphism, not say merely that the two pictures have the same image.

**Implication for the absolute-shtuka effort.** The model supplies an actual atlas, base change, a convolution, and a sharp diagnostic for losing phase under forgetting. It suggests demanding both a represented frame cover and a comparison/realization object before discarding inertia. Neither pointed sets nor this finite graph constructs Scholze's motivic overlap spaces, integral Tate modifications, or estimates for abc. The finite calculation is a stress test for a proposed geometric definition, not a shortcut around its descent.
