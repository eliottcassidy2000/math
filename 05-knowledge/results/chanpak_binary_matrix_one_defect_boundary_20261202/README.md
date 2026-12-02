# The 7 and 21 gaps on the one-defect boundary of tournaments

A loopless binary matrix is a digraph: at each unordered pair we may have neither, either, or both arcs. Loops do not affect Hamiltonian paths. We classify the **one-bidirectional-pair** boundary at counts 7 and 21 for all orders, and identify two genuinely different mechanisms on the **one-missing-pair** boundary. This builds on the [prime–septuple reduction](../chanpak_prime_atoms_paired_septuples_20261202/README.md).

## One contact gives a four-corner count

Fix every other pair of a binary digraph, and let \(P_{00},P_{10},P_{01},P_{11}\) be the Hamiltonian counts for the four states of one pair. No spanning directed path uses both opposite arcs. If \(A,B\) count the added paths using each respective arc, then the counts are \(P_{00},P_{00}+A,P_{00}+B,P_{00}+A+B\). In particular
\[
                    P_{00}+P_{11}=P_{10}+P_{01}.
\]
When all other pairs are tournament pairs, the middle two counts are odd by Rédei. If the defect count is odd, so is the opposite defect count and \(A,B\) are nonnegative even. Thus filling a missing pair can only leave the height or move up by an even number; resolving a double pair can only leave it or move down by an even number. At 7 and 21 equality is forbidden because neither is a tournament count. For a self-contained finite check of the two gaps use the earlier replay through order 6 and [Busch's strong-tournament bound](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf): any strong tournament of order at least 7 has at least 25 paths, and SCC sizes contribute by multiplication.

## Complete classification on the double-pair side

**No semicomplete digraph with just one bidirectional pair has 7 paths. A semicomplete digraph with just one bidirectional pair has 21 paths if and only if its sole nonsingleton strong component is one of two six-vertex cores below.** Here semicomplete means every distinct unordered pair has at least one arc.

Indeed let a strongly connected one-double digraph have marked pair \(u,v\) and at least three vertices. At least one of the two tournament resolutions is strong. Otherwise deleting either arc destroys strong connectivity, which means there is no alternative path from its tail to its head. Consequently after deleting both arcs \(u\) and \(v\) have no path in either direction between them. Every other vertex must either beat both or lose to both; mixed comparisons would give a two-step path between the endpoints. If both sets are nonempty, strong connectivity requires an arc from the set that loses to both into the set that beats both, which supplies a three-step path between the endpoints. If only one set is nonempty, strong connectivity fails. Both cases contradict the hypothesis.

A tournament resolution cannot have more paths than the digraph. At height 7 the strong defective core therefore has order at most 4 by Busch's bound; at height 21 it has order at most 6. The order-two double pair has count 2. The replay exhausts all other arcs with the defective pair fixed at \(0,1\), and quotients only by relabelings preserving \(\{0,1\}\). There is no strong double 7 and exactly two strong double 21s, with outgoing masks
\[
 (34,13,1,5,15,30),\qquad(58,13,1,4,14,30).
\]
They are distinct isomorphism classes exchanged by taking converse. In both, the four counts, ordering the two tournament resolutions by their height, are
\[
                  (\text{neither},\text{single},\text{single},\text{both})
                   =(15,17,19,21).
\]
Finally the SCC condensation of a semicomplete digraph is an ordered join with complete forward interfaces. Its count is the product of component counts. A nontrivial factorization of 7 is impossible; one of 21 needs a factor 7, unavailable on either the strong one-double or tournament side. Hence the complete graphs at count 21 in this classification are precisely the two cores with arbitrary transitive prefix and suffix.

## Missing pairs, the triangle, and endpoint counts

The one-missing-pair boundary behaves differently. The least strongly connected examples with 7 paths have order five. There are five at that order. Their two completions have counts \((9,9),(9,13),(9,15)\) with multiplicities \(2,2,1\), respectively. At order six there are twelve strong missing-pair cores with 21 paths, and none at smaller order. This is a finite census, not an all-order classification of strong missing-pair cores. In unrestricted binary digraphs the smallest orders are four for 7 and five for 21: the replay has examples; with three sites there are at most six permutations, and with four sites a graph is either fully bidirected (24) or loses at least the six permutations using a fixed absent arc.

One count-7 example on the missing-pair side has masks \((16,4,1,7,14)\). Joining it to the directed triangle multiplies its count by three and produces 21 without fixing its defect. This lift is different from the all-order double-pair classification, where 21 is always a single strong core. More subtly, a missing arc between two **different** SCCs can cause either gap even when every SCC is a tournament. The local count for consecutive components \(D_1,D_2\), with missing connector \(u\to v\), is
\[
                   H(D_1)H(D_2)-E_u(D_1)S_v(D_2),
\]
where \(E_u\) counts ending at \(u\) and \(S_v\) counts starting at \(v\). Other components contribute their ordinary product. To see this, get the forward SCC order from a spanning path (if the count is positive); for all pairs of components, all present connections point forward. There is only one absent connection, and it matters only if consecutive. For general binary digraphs the corresponding count is a chain product of endpoint matrices: the strongly connected component (SCC) block records the number of internal spanning paths for each start and finish, and the interface matrix records available arcs. A condensation DAG with a Hamiltonian path has a unique Hamiltonian order, since that path forces the precedence of every pair of blocks. Thus there is no sum over competing component orders.

For a strong tournament of height \(h>1\) each marked starting or ending count is at most \((h-1)/2\). In fact every path ending at \(u\) gives a path on deleting \(u\); insert \(u\) instead just before the first vertex it beats, which exists by strong connectivity. If the first beaten site is not first overall, its predecessor beats \(u\), so the insertion works. This is an injection into paths not ending at \(u\), and oddness gives the stated bound. Reverse orientations for the start bound.

Here is an exact consequence when **both** SCCs beside the missing connector are nonsingletons. The local count cannot be 7, and is 21 precisely when both blocks have five paths and the marked counts are both two. Indeed the defect removes strictly less than a quarter of their product, so at local height 7 the odd product is at most 9, leaving \(3\cdot3\) and at most one deleted path, which cannot give 7. At 21 the product is at most 27 and at least 21; the only products of two realized counts \(>1\) in that range are \(5\cdot5\) and \(3\cdot9\). The second deletes at most \(1\cdot4=4\), not the needed six, and the first deletes four exactly in the case stated. No further nonsingleton SCC can contribute at count 21 in this case: its product would have to divide 21, and a factor of 3 would demand local count 7. The replay constructs the 21 example from a five-path tournament and its converse. If one boundary SCC is a singleton, the residue is \(h-E_u\) or \(h-S_v\); for example \(9-2=7\) with a deleted exit, and the other components can include a directed triangle to give 21.

For Chan–Pak, these formulas suggest an endpoint-aware repair rather than scalar multiplication by 7: try to implement a controlled subtraction such as \(h-E_u\) or \(h_1h_2-E_uS_v\) **inside a strong tournament**. Directly joining complete interfaces cannot do it, and resolving the single doubled pair in a 21 board only gives 17 or 19. The exact forbidden counts show where any proposed universally faithful tournament simulator of these defective ports must break.

The [marked product switch](../chanpak_marked_product_switch_20261202/PRODUCT.md) implements a literal one-arc subtraction in strong tournaments. The left input realizes any prescribed even endpoint count and the right input is an arbitrary supplied pointed tournament. The six-vertex kernel gives a prime-to-septuple example.
