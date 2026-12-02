# 1083 as a height, a wedge budget, and a free-orientation count

A targeted archive search found three literal roles for 1083 and one nearby foil. The new results below are a CRT compression of the cyclic completion problem, a classification of its eight fully affine choices into four classes, and an exact +2 tournament witness at the absolute target 1083. The two cyclic and Moore boards use different vertex sets.

## What the archive actually says

| Session | Role of 1083 | Idea that transfers |
|---|---|---|
| [November 3: literal returns](../return18979_palindrome_20261103/RETURNS.md) | A rooted order-13 parent of a strong one-ready 18,977 target has height 1,083 and port profile 17,895; it is not an adjacent-height move. | A scalar count is not enough; retain the marked physical operation. |
| [November 8: eternal colours](../../../01-canon/theorems/THM-4930-eternal-colours-which-odd-path-counts-are-ever-self-converse.md) | 1083 is on the list of low path totals carried by strongly connected self-converse tournaments of order 13. The whole stated range is already born by order 9. | Birth, converse behaviour, and ability to make a subsequent edit are distinct questions. |
| [November 18: two black lines](../chanpak_moonshine_prime_blocks_20261118/INVERSE_METAGRAPH.md) | The width-four route is \(1083\to1299\to203\), a literal two-line detour with overshoot. | Keep both ends and the shared intermediate board. A metagraph line is distinct from a single physical arc reversal. |
| [November 29: signed winding](../moore_mazur_contacts_20261129/DYNAMICAL-WEDGES.md) | Closing same-generation wedges of the directed cyclic support on 57 labels leaves \(2^{1083}\) labelled completions. | Factor the remaining freedom into CRT fibers, not a scalar exponent. |
| [November 29: Pollock and unit-distance hinges](../pollock_hadwiger_pythagorean_hinge_20261129/README.md) | 1083 is among 15 targets missing from five-tetrahedral forms with two symmetric pairs whose centers differ by at most one. | See whether moving the center is exactly the missing degree of freedom. |

The [strong-tournament bound in the degree-57 representation](../moore_micro_macro_width_20261202/README.md) makes 1083 an exponent in \(5^{1083}\); the [rooted wedge pack](../moore_endpoint_wedge_packing_20261202/README.md) makes it a number of disjoint wedges. These are related size effects, not path counts of those large boards. In contrast, the [1089 seam](../metagraph_1089_dual_seam_profiles_20261202/README.md) uses \(1089=33^2\) both as a path-cover reading and as an ordinary height multiplier, by two different collars. A match in the archive is worth using only after separating these observables.

## Why the 57-label completion has exactly \(3\cdot 19^2\) free bits

In CRT labels \((x,b)\in\mathbb F_{19}\times\mathbb Z/3\), all nine forced strides \((-2)^j\bmod57\) have second coordinate 1. Their first coordinates run exactly through the nonzero quadratic residues: -2 has order nine modulo 19. Thus on the 19 base labels put the Paley arrow \(x\to y\) when \(y-x\) is such a residue. Every base arrow forces **one directed matching** \((x,b)\to(y,b+1)\) between its two three-site fibers. Six of the nine contacts over each base pair remain free, as do three contacts inside every fiber. Hence
\[
 6\binom{19}{2}+3\cdot19 = 3\cdot19^2 = 1083 .
\]
A common translation of the layer \(b\) divides those contacts into free orbits of three, so requiring this symmetry leaves exactly \(2^{19^2}\) labelled completions. In the [Moore packing](../moore_endpoint_wedge_packing_20261202/README.md), 19 branch triples each contribute 57 wedges (54 retained leaf wedges and three centered at the branch heads), again \(19\cdot57\). The exact common mechanism is three-site batching over a 19-scale quotient, but the cyclic-board third-layer action does not give a Moore automorphism or a canonical bijection between physical edges and wedges.

## Eight affine completions, exactly four isomorphism classes

Require both cyclic translation on 57 labels and multiplication by -2. Translation fixes the orientation choice per stride class; multiplication by -2 runs transitively over the nine Paley-forward residues without changing layer displacement. Thus the set A of Paley-forward layer displacements is a subset of \(\{0,1,2\}\) containing 1, and the vertical direction v is 1 or 2. A displacement not in A points backward. This gives eight labelled choices. In each case the affine group of order \(57\cdot9=513\) acts freely on ordered Hamiltonian paths: fixing an ordered spanning path pointwise fixes every vertex. Consequently all eight Hamiltonian path counts are multiples of 513, without counting a single path.

Base inversion \(x\mapsto-x\) takes A to the complement of \(-A\) and preserves v. Layer inversion \(b\mapsto-b\) takes A to \(-A\) and changes v to \(-v\). The resulting four pairs and their separating invariants are:

| Choices paired by an explicit relabelling | Directed four-cycles |
|---|---:|
| \(A=\{1\},\{0,1\}\), both \(v=1\) | 190,323 |
| \(A=\{1\},\{0,1\}\), both \(v=2\) | 178,011 |
| \(A=\{1,2\}\), either v | 157,491 |
| \(A=\{0,1,2\}\), either v | 161,595 |

The four-cycle calculation is exact: for each stride set S iterate cyclic convolution of its indicator four times, take the coefficient at zero, multiply by 57 and divide by four. A closed walk of length four in a tournament cannot repeat an internal vertex, as that would force a loop or a directed digon. The last class consists of three-cycles replacing each Paley vertex; the other classes already differ from it at this low-order statistic. Nothing in this classification assumes a degree-57 Moore graph.

## The same absolute value gets a literal edit and an exact center relaxation

A nine-vertex tournament with outgoing masks
\[
 (18,488,27,49,290,261,61,381,77)
\]
has 1083 Hamiltonian paths. Flipping the single arc on sites \(\{2,8\}\), zero-indexed, gives **1085**. The old [transitive-spine apex inverse](../apex_unit_bridge_inverse_20261202/README.md) rejects 1083: its four possible starts at \(k=11\) are \(999,1051,1061,1115\). The [one-sided off-apex padding](../off_apex_binary_tail_unit_bridge_20261202/README.md) rejects it by its sole lower residue 15 mod 18. This is a certificate at an exact target outside both constructions. It claims neither two protected gains on the same board nor a general prescribed-height inverse.

There is also a cross-link inside the archived two-black-line detour. With \(T_n=\binom{n+2}{3}\), both **1083 and its landing height 203** fail the Pollock center-gap 0–1 test; both are rescued at gap two by the same simple five-index form:
\[
 203=3T_1+T_5+T_9,\qquad 1083=3T_3+T_7+T_{17}.
\]
More generally \(3T_n+T_{n+4}+T_{4n+5}\) has centers \(n,n+2\) from pairs \((n,n)\) and \((n,n+4)\). The recorded overshoot 1299 needs no relaxation (for example indices 5,7,0,12,16 have both centers at 6; the replay checks six gap-zero parameter choices). The archive's whole scalar detour family has endpoints \(h=64\cdot2^w+59\) and \(t=12\cdot2^w+11\), so \(3h-16t=1\) exactly, not merely mod a convenient integer. This verifies coprimality of the two counts at every width. It does not imply a two-center representation or a center-gap obstruction at every width.

The useful next target is to replace the nine-vertex one-off flip by a family with a preserved cut signature, as in the off-apex construction, but no longer restricted to lower heights 15 mod 18. The Pollock example points to a local parameter worth varying rather than to a proof that modular coverage supplies the missing target.

Replay: node replay.js verifies the CRT count, all eight four-cycle counts and the displayed isomorphism pairs, the nine-vertex arc flip by subset DP, and the finite Pollock center-gap counts.
