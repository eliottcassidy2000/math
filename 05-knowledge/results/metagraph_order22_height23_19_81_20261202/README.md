# Order 22 is not height 23: the 19 and 81 tests

Write \(N\) for the vertex order of a tournament and \(H\) for its number of directed Hamiltonian paths. The [persistent \(8+9\) bundle](../metagraph_catalan_persistent_bundles_20261201/README.md) says that for every \(N\ge22\) there are two paired-converse nodes with that split. Chan–Pak asks for every odd **height** greater than 23 to be attained (23 is already attained and the smaller odd heights other than 7 and 21 are handled by the finite spectrum). A proof of one is not a proof of the other: the order quantifier lies on the other axis.

In fact a single height witness already persists at every larger order: append one sink at a time, which every Hamiltonian path must visit last. For any minimum size \(n_{\min}(h)\), the vertical line at a realized height \(h\) consists of all \(N\ge n_{\min}(h)\). Chan–Pak concerns whether those lines exist for every odd \(h>23\); an all-orders construction can live on just a few lines.

## The literal two-height construction and a joint refinement

The fixed \(8+9\) seam source is the ordered join of two width-eight wings (mask 25784, height 651 each) and a middle block of height 43 at even order (mask 92 at width six) or 135 at odd order (mask 1336 at width seven). The neutral transitive collars have height 1. Hamiltonian paths concatenate across an ordered join, so the complete \(8+9\) existence statement holds with **only two source heights**:
\[
651^2\cdot43=18{,}223{,}443,\qquad
651^2\cdot135=57{,}213{,}135.
\]
In particular this construction does not visit height 22 or 23. More generally no construction in which the source joins two positive-height nontrivial wings of height greater than 1 can cover prime heights by that mechanism.

There are also non-transitive neutral collars. These change the source height while passing both bundle counts unchanged:

| Width | Source mask | Target mask | Reflected target | Doubly pinned counts | Source height |
|---:|---:|---:|---:|:---:|---:|
| 3 | 1 | 0 | 0 | (1,1) | 3 |
| 4 | 2 | 1 | 4 | (1,1) | 5 |

Place \(a\) copies of the first collar and \(b\) copies of the second in mirrored positions on both sides of the middle, so the target core sequence is still palindromic. The [exact seam-product rule](../metagraph_catalan_persistent_bundles_20261201/README.md) preserves \((8,9)\), while the height is multiplied by \(9^a25^b\). The cost is \(6a+8b\) vertices, and transitive padding can add any further even number of vertices. In particular **four triangle collars multiply the source height by \(81=9^2\)** at a cost of 12 vertices, with the split still exactly \(8+9\). Thus one can move in both axes in a single construction, but this refinement is multiplicative and does not supply a height selector for arbitrary odd integers.

## Low-height controls at 19 and 81

The [nine-odd-cycle flip](../moore_split_quaternion_chanpak_packing_20261201/README.md) gives a genuine height change \(19\to23\): a physical arc reversal leaves the inventory of nine single odd cycles unchanged and introduces one disjoint pair, of packing weight 4. The nearby number 21 would need half that pair *at the same inventory*. This is not the same operation as moving from the 8-channel to the 9-channel of a metagraph bundle.

For a direct check of what a fixed height can and cannot tell us about a bundle, use these rooted templates (all masks in this table use only nonconsecutive pairs):

| Order | Strong source mask | Source height | Target core | Reflected target core | Doubly pinned split |
|---:|---:|---:|---:|---:|:---:|
| 6 | 10 | 19 | 9 | 520 | (1,0) |
| 7 | 185 | 81 | 674 | 12928 | (1,0) |

The permitted source masks are respectively 1014 and 28510 on the occupied sheet, with none on the other. Each source and target core here is individually nonself-converse. Give each side of the middle core the same transitive source wing of width \(k\ge2\) and its usual flipped target wing. The seam rule makes this an exact \((1,0)\) black bundle between two genuinely paired-converse nodes. The source heights stay 19 at all even orders from 10, and 81 at all odd orders from 11. The central target 674 has height 23 **before adding the wings**; nothing in the seam count says the padded strong target still has this height.

On the other hand, \(81=3^4\) also has a self-converse realization at every order \(N\ge12\): order-join four directed triangles with a centered transitive block of length \(N-12\) between the second and third triangle. This realization has no two distinct source sheets at all. Therefore at every **odd order from 13**, even the complete data \((N,H)=(N,81)\) do not decide whether the source has two sheets. This makes the role of structure versus height explicit at precisely the value already singled out by the decimal checksum work.

Finally, for a paired-converse source with distinct target pair, the total \(a+b\) of one bundle is at most \(H/|\mathrm{Aut}(T)|\): each orbit uses a distinct tiling on the chosen source sheet. Thus \(8+9\) imposes a necessary slot count of 17 but no general height-sufficiency implication. A useful Chan–Pak bridge would need a controlled operation on \(H\) or on its inverse witness, not merely a guarantee of extra parallel lines at larger \(N\).
