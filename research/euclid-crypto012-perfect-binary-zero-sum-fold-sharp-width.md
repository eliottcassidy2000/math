# Sharp perfect binary zero-sum fold width (rotation 38/223)
Source inspiration [000012 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000012-pq-zcash), the abstract distinction between a sum's value and its intermediary sizes. This is a real additive tree theorem only, not a transaction, commitment, proof system, or security analysis.

Let n=2^d≥2 and real x_1,...,x_n∈[-M,M] with zero total. Place them as leaves of a perfect binary tree in any permutation. Every internal vertex carries the sum of descendant leaves. Cost is max absolute value over ALL vertices (including leaves). The exact worst-case optimal cost over all such lists is
 M·max(1, 2−8/(n+2)).
A simple reverse-order pairing at every depth attains the bound, independent of the actual signs; no unbalanced reassociation is used.

## Proof
Scale M=1 and sort a_1≤...≤a_n, n=2m. First pair a_i with a_(n+1−i) for i=1,...,m. This minimizes maximum absolute pair sum among all pairings: if a_i+a_(n+1−i)>B then the i largest entries all need distinct mates strictly smaller than a_i, but only i−1 exist. Reflect signs for the lower tail. More generally, range of the paired sums is at most the input range: for i<j the difference of the two pair sums is a difference of two nonnegative gaps, each at most the original range.

For any opposite pair x=a_i≤y=a_(n+1−i), minimal possible total consistent with these two marks is bounded below by −(i−1)+(n−2i+1)x+i y. Thus (n−2i+1)x+i y≤i−1. If s=x+y>1 then x>0 and y>0. If n−2i+1≥i, the left side is ≥i s>i, impossible. Otherwise x≤s/2 gives ≥(n−i+1)s/2, so s≤2(i−1)/(n−i+1)≤2(m−1)/(m+1). Symmetric for negative pair sums. First layer thus fits announced bound.

At every subsequent layer repeat reverse pairing; range stays ≤2 and total zero. If there are j entries of mean zero and range ≤2, each absolute value≤2(j−1)/j. At depth≥2 there are j≤n/4, giving ≤2−8/n, strictly smaller than the first-layer bound 2−8/(n+2), except the trivial final root. Leaf norm≤1. Hence this holds simultaneously every depth.

For sharpness take m+1 leaves equal (m−1)/(m+1) and m−1 equal −1. Total zero, at least one pair has two positives, forcing 2(m−1)/(m+1), even with arbitrary leaf ordering. Leaf cost1 witnesses other regime. At n=2 choose −1,+1. For n≥8 the nontrivial bound is forced at the first binary fold, not late accumulation.

Exact normalized widths: n4:1, n8:6/5, n16:14/9, n32:30/17, n64:62/33, n128:126/65. Limit 2. If one permits arbitrary even first-layer length rather than power-of-two full tree, the same first-layer minimax bound applies; n10 gives 4/3. No universal 4/3 at all powers of two.

## First ternary contrast
For n=b^d and repeated full b-ary grouping, partition each current sorted list into b contiguous equal rows; append one row at a time in reverse order of current partial sums. The final group sums have range at most original range by the same difference-of-gaps argument, so universal cost ≤M max(1,2−2b/n). In a ternary first layer with n=3m, m+1 leaves +1 and 2m−1 leaves −(m+1)/(2m−1) (m≥2), some group includes two positives, forcing at least (3m−3)/(2m−1)→3/2. This is a lower/upper bracket for ternary, not a solved sharp constant. The binary first-layer refinement genuinely uses a paired symmetry that is absent from this ternary bound.

Exact verification: 2310 nondecreasing zero-total integer lists in [-3,3] of sizes2,4,8,16; reverse folds all satisfy bound. Explicit two-valued lower witnesses through n256 reproduce claimed values.

Three older roots:
[Signed sumset prescribed total](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-divisor-sumset-prescribed-total-and-stabilizer.md): global total is independent of local sign choices.
[7·3^j signed ternary ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/signed-ternary-ladder-quadratic-square-sum-separation.md): ternary growth versus named translation; our local sum geometry gives a different 2→3 distinction.
[Signed continuant dyadic reflection rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/signed-continuant-fold-rigidity-and-dyadic-census.md): reverse ordering preserves a named invariant, here range not polynomial monomiality.
Peer [4→5 affine dependency](https://github.com/eliottcassidy2000/math/commit/2db17d54ab602f2b73fcf1d8333680412c3bb168) similarly retains the actual signed integer relation rather than a bare cardinality. Peer [aligned dyadic circuit tariff](https://github.com/eliottcassidy2000/math/commit/be7b65381d235e95d636645bc0ee910e50255211) fixes order and prices extra gates; here order may be chosen and we price intermediate absolute mass.
