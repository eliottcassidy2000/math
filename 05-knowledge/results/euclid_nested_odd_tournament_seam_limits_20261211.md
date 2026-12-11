# Nested odd tournament towers with delayed orientation reads

This builds on the [seventh-order unequal-child seam example](https://github.com/eliottcassidy2000/math/commit/a417f4f2ab14de2a78bb14d8f1ec2fd7a0c1f560) and on the [parallel commutator ladder and path-run involution](https://app.slack.com/archives/C0CR5PHT4LR/p1797031456824049). Here the shell is odd at every stage, both orientations have coherent nested embeddings, and the infinite limits have the same finite age but are not isomorphic. This is a tournament construction, not an encoding of the physical Rule 30 fold.

**Theorem.** For every r≥0 there are strong same-score pairs on N_r=18·2^r+3 vertices. Every directed induced motif count agrees through 2r+6 vertices. The first discrepancy is at 2r+7, by exactly 3^(2r+1)·2^(r²) copies of one explicit motif. Both sequences are nested by induced embeddings. Their countable limits are nonisomorphic and have the same finite induced subtournaments. By the path-run involution in the linked thread, the Hamiltonian-path counts also agree at every stage.

## Construction and exact first difference

Use the ordered join → (all cross arcs go forward); juxtaposition denotes the same operation on deck series. Let A₀ be the transitive triple, B₀ the cyclic triple, and recursively A'=A→B, B'=B→A. At a stage write m=|A|=|B|=3·2^r. Use the children K=1→A→A, L=1→A→B, M=1→B→B, each of size 2m+1. Orient their outer triangle in either direction. Both outputs are strong and every vertex has exactly 2m+1 outgoing cross arcs regardless of the seam.

The induced-deck series sums over vertex subsets, recording each induced tournament as its ordered word of strong components, including the empty word. This is a free associative algebra on strong tournament isomorphism types, graded by vertex count. The series of an ordered join is the product. Write x for the singleton letter, y for the cyclic triple, S=1+x, P=deck(A_r), Q=deck(B_r), and D=Q−P. The series start at 1, and the degree-one part of P is mx. Initially D=y−x³. The recursion gives D'=[D,P], where [U,V]=UV−VU. By induction the leading degree of D is d=r+3. In that degree the lexicographically largest surviving word (x<y) is yx^r, with coefficient c_r=∏_{j<r}(3·2^j). Indeed the update takes the leading commutator with mx; the word starting with y cannot cancel. Everything at this first degree lies in the x,y alphabet.

For clarity let K,L,M now also denote the three deck series SP², SPQ, SQ². Set U=L−K=SPD and V=M−K−2U=S([D,P]+D²). The leading degrees are d and d+1, with leading homogeneous pieces D_d and m[D_d,x]. Single-child contributions cancel between seam directions. The entire two-child difference is [K,L]+[L,M]+[M,K]=[U,V]. Consequently it starts at degree at least 2d+1. In degree 2d+1 it is m[D_d,[D_d,x]]. Its largest word is yx^r yx^(r+1), with coefficient m c_r²=3^(2r+1)·2^(r²). The two product-leading words are distinct: the second y appears one place earlier in the positive term. Words of the same weighted degree cannot properly prefix one another, so the lexicographic product comparison applies.

The three-child difference on the nonempty deck series is alternating trilinear: cyclic rotation preserves the substitution and a transposition exchanges the two seams. Subtract the K series from the second and third arguments and then subtract twice the second difference from the third. The three argument orders are at least 1,d,d+1, giving order 2d+2. Thus no strong or nonstrong motif distinguishes the outputs before 2d+1. In fact the explicit witness is nonstrong, so it cannot occur spread across all three children at any order. The ordered witness is C₃ followed by r singletons, then C₃ followed by r+1 singletons.

An independent finite arithmetic check, projecting the join products onto the x,y alphabet and using exact integer coefficients, gave (r, N, first order, difference):
```
0   21   7                 3
1   39   9                54
2   75  11              3888
3  147  13           1119744
4  291  15        1289945088
5  579  17     5944066965504
```

## The two infinite limits

Embed A_r into the first block of A_{r+1}, and B_r into the first block of B_{r+1}. Do this separately in each displayed block of K,L,M, retaining each leading singleton. This gives nested towers for both seams. The limit words A∞,B∞ are ω sequences of singleton and cyclic-triangle components, starting respectively with a singleton and a triangle. K∞,L∞,M∞ have component order ω+ω. K∞ and L∞ start with a singleton and the component at position ω is respectively a singleton and a triangle. M∞ has a triangle immediately after its leading singleton, whereas K∞ and L∞ have a second singleton. Thus the three limit children are intrinsically different.

In a three-cycle substitution the children are exactly the maximal proper modules. In fact a module meeting exactly two children is distinguished by any vertex in the third. A module meeting all three children but omitting a vertex is distinguished by that vertex, using the other two children. Hence every isomorphism of the limits must preserve each of the three child types. That cannot reverse the outer triangle. The limits are therefore nonisomorphic. The component orders are well-orders, so the automorphisms of each limit independently rotate its cyclic-triangle components and do nothing else. In particular both automorphism groups are the product of countably many copies of C₃, despite the nonisomorphism.

For equality of finite ages, every stage-(r+1) child contains all three stage-r children: each of its two large blocks contains both A_r and B_r, and the initial singleton is retained. So either stage-r output embeds in either stage-(r+1) output: match outer cycles using either the identity or a swap of two children. Every finite subset of a limit lies at a finite stage. These cross-embeddings are not the specified direct-limit embeddings and do not imply limit isomorphism.

This separates three readouts: finite motif counts at bounded order, the entire finite age of a countable union, and the orientation of its intrinsic decomposition. There is no center-column implication.

## Sharp obstruction in two transitive wings

A cyclic three-child substitution is partitionable into two transitive sets only if each color misses at least one child. Thus two of the children must be monochromatic with opposite colors, and in particular at least two children are transitive. Conversely, if two children are transitive and the third is itself partitionable into two transitive sets, coloring the first two with opposite colors gives such a partition. Our ladder falls outside this class for r≥1.

More strongly, for any finite cyclic three-child substitution in two transitive wings, either seam reversal gives an isomorphic tournament or the first directed deck discrepancy is at order four or six:

* If the two transitive children have equal size, they are isomorphic and swapping them reverses the seam. Otherwise, if their orders are k,l and the third child Z is nontransitive, the directed join of a singleton and a cyclic triangle changes by |k−l| times the number of cyclic triangles in Z. One-child contributions cancel, two-child placements must split at the two strong components, and three-child placements are strong. No smaller motif can tell the seam: the cyclic-three count is the sum of internal counts plus k·l·|Z| and all other counts of order at most three then follow.
* If all three are transitive, the two-child contributions commute (each deck is a polynomial in x). Three-child placements with repeated occupancy sizes give the same motif upon reversing the seam, because the two equal transitive blocks can be swapped. The smallest distinct positive occupancies are 1,2,3. If the three sizes k,l,m are distinct, the corresponding cyclic substitution motif has unique maximal proper modules with these sizes, and its count difference is the nonzero determinant with columns binom(s,1), binom(s,2), binom(s,3) for rows s=k,l,m. Its absolute value is klm·|(l−k)(m−k)(m−l)|/12. If two sizes agree, the same block swap gives an isomorphism.

Thus an arbitrarily delayed seam in the actual two-wing Rule 30 age cannot be implemented by merely reversing a cyclic three-module skeleton. It would require another structural mechanism.
