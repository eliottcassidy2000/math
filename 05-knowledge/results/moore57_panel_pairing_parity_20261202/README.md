# Paired-slot symmetry cannot survive on 49 observed Moore branches

Follow-up to the [metagraph matching-parity factorization](../metagraph_slot_parity_matching_factor_20261202/README.md) and [49-branch erasure reconstruction](../moore57_exact_branch_erasure_20261201/README.md). This gives a local rejection rule on a partially specified degree-57 candidate. It is conditional on existing reconstruction and automorphism results, not a disproof of the Moore graph.

## The same two-sheet arithmetic, but on actual contacts

Take k fully observed branches, each with 56 leaf slots, with all mutual interfaces specified. A simultaneous pairing is a fixed-point-free involution \(\tau_i\) of the slots in every branch i such that \(M_{ij}\tau_i=\tau_jM_{ij}\) at every observed interface. On the 28 pairs per branch an interface is now a permutation with one stay/switch bit per pair. Composing paths adds those bits along the transported slot, just like composing sides of a metagraph bundle. Counting two routes in a target pair does not guarantee one hit on each actual sheet; the bits must disagree. Conversely, if every one of the 56 actual endpoint multiplicities is odd, the fixed total of 56 makes each multiplicity exactly one.

As in the metagraph, the paired-slot adjacency has a mod-2 factorization. On the observed leaf adjacency X let \(N=I+\tau\), where \(\tau\) is the direct sum of the slot involutions. Here \(\ker N=\operatorname{im}N\); the pair sums carry the collapsed adjacency Y, and the quotient carries the same block by N. Thus \(\det(tI-X)=\det(tI-Y)^2\) over \(\mathbb F_2\). This is a **necessary signature of a genuine pairing**, not a sufficient test for one. The stronger rejection below tests the slot maps themselves.

## An extension theorem for local symmetries

Call a panel symmetry a permutation of the observed leaves preserving their adjacency and their partition into branches, allowed to permute those branches. If the panel has at least 49 branches and extends to a Moore graph, every such symmetry extends **uniquely** to an automorphism of the full rooted graph: transport the labels of a completion by the proposed symmetry and use the erasure theorem's uniqueness up to relabeling the erased part, fixing the observed part pointwise. For uniqueness, any full automorphism fixing the panel pointwise fixes each erased leaf. It has at least two observed neighbors, and no two vertices of a Moore graph have the same two neighbors. The erased heads are then determined by their leaves. This also shows that extensions respect composition and preserve the order of each symmetry.

In particular, [Ishida's no-involution theorem, currently cited here as a preprint](https://arxiv.org/abs/2606.29183v2), implies that **any** nontrivial involution of a 49-or-more-branch panel preserving the branch partition rejects that panel. It can exchange branches, exchange slots within them, or mix the two. The symmetry need not be visible on the deleted contacts.

If the symmetry fixes every observed branch individually, we can say more: **the only such symmetry is the identity**, even allowing non-involutions. Here is a finite-group argument with an efficient test.

1. Choose one observed branch a as anchor; relabel the others so their matchings with a are identities. Then a branchwise symmetry is a single permutation h of the common slots commuting with every observed link. Those links generate the based transport group. If the panel extends and has \(k\ge30\), this group is transitive: between two observed branches, the direct route and the \(k-2\) retained intermediate routes have distinct endpoints, all in the same orbit after the gauge. Thus each orbit has size at least \(k-1>28\), leaving only one orbit on 56 slots.
2. The centralizer of a transitive group acts semiregularly (a commuting permutation fixing one slot fixes all). Its order therefore divides 56. If a nontrivial panel centralizer exists at \(k\ge49\), it has a prime-order element of order 2 or 7.
3. The order-2 case is excluded by extension and Ishida. In the order-7 case the full extension fixes the root and at least 49 heads, hence at least 50 vertices, contradicting the bound of **37 fixed vertices** in Ishida's Theorem 1.2. Thus the centralizer is trivial.

This excludes a regular transport group on any such panel, since right translation centralizes the regular left action. In particular an abelian or cyclic slot model cannot be rescued by leaving eight branches arbitrary, even when the deleted interfaces are allowed to use all permutations.

The step preserving order matters: an apparent pair swap on a panel cannot secretly extend as a four-cycle on hidden vertices. Pointwise faithfulness rules that out.

## A search rule and a quantitative consequence

The test does not require vertex-permutation enumeration. In the anchor gauge, take the nonidentity observed link maps as generators of H. For each candidate destination y of a fixed slot x, propagate the pair \((x,y)\) simultaneously under the generators. If H is transitive, this pair orbit is the graph of a commuting permutation exactly when each first coordinate has one image: the resulting map is equivariant, and its image, being nonempty and H-invariant, is the whole slot set. A nontrivial answer rules the panel out. Nontransitivity is its own rejection for \(k\ge30\), assuming all observed endpoint constraints are satisfied by a putative completion.

For any proposed family of pairings on *all* 57 branches of a hypothetical Moore graph, mark a bad interface where \(M_{ij}\tau_i\ne\tau_jM_{ij}\). The bad-interface graph has independence number at most 48. Otherwise 49 branches would inherit a simultaneous pairing. Hence its vertex-cover number is at least **9**: deleting eight branches, however chosen, can never remove all visible pairing failures.

There is also an edit bound from the older [frozen-star theorem](../moore57_quadratic_tensors_20261125/WILSON-ACTION-AND-RIGID-MOORE-CHARTS.md). Compare the chart to its relabeling by all the slot pairings. The altered links are exactly the bad ones, so if m branches are untouched, the theorem gives \(m\le27\) and at least \(\lceil(57-m)(m+1)/2\rceil\) bad interfaces. This is at least **29** with no untouched branch, **56** with one, and **108** with three or more. Each bad link changes at least four leaf contacts from the old matching: the mismatch permutation is a product of two distinct fixed-point-free involutions, whose alternating matching cycles have length at least four where they differ. Thus the 29-interface bound already entails at least 116 removals and as many additions. The older theorem is about two different valid charts; the novelty here is using an arbitrary proposed pairing to supply that comparison, and the 49-branch result controls the location, not just the number, of failures.

The conclusion does **not** prohibit making arbitrary pairs of slots for bookkeeping. It prohibits choosing them so that every actual contact respects the pairing on a large observed panel. As in the metagraph, counts can fold cleanly before the permutations that would realize the fold do.

Replay: node replay.js checks the transport-centralizer decoder on the Petersen and Hoffman–Singleton charts and on 56-slot tests with and without a pairing, and verifies the mod-2 quotient calculation and numeric bounds.
