# The 113 and 127 contacts as a marked tournament problem

**PROVED with finite exact certificates.** There is a common one-vertex tournament extension increasing the Hamiltonian path counts 13 and 27 to 113 and 127. Keep the new vertex and all its comparisons fixed. Across **all finite orders**, the minimum number of old arc reversals between those endpoints is five. No walk between them keeps the increase equal to 100. The least possible worst deviation from 100 is **26**, rising to **34** if the walk must be shortest. The exact 100 component at 27 consists, up to exterior padding permutations, of **six labelled states**, with every nonzero count change equal to six in absolute value.

## What the prime data retain

Use the [larger-parent convention](../../../research/gilbreath_opposite_staircases_causal_source_exception_20261213.md) on consecutive odd prime half-gaps, with index zero at 3→5. Read R backwards as taking the parent one column to the right. In the last column below the tolls are read **forwards** from the source.

| Cell $(x,t)$ | Backwards | Sibling heights paid |
|---|---|---|
| $(21,7)$ | $R^7$ | 2, 1, 0, 0, 0, 1, 1 |
| $(24,8)$ | $L^4R^4$ | 2, 1, 0, 0, 0, 0, 1, 1 |

Both arrive at half-height two from the same seven at source 28. Suppressing zeros preserves the tolls, but loses one time step and the branch direction. See [the square-sum and knight analysis](GILBREATH-SQUARE-KNIGHT.md) for the prime-rank overshoot and [the six-loss problem](GILBREATH-SIX-LOSS.md) for the path bound.

The first contact gives the two numbers 7 and 21 omitted from the Hamiltonian spectrum at every order [THM-1370, spectrum omissions](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md). Translating both by six gives $(13,27)$, then by 100 gives $(113,127)$. All three pairs have difference 14. Only the last is the consecutive-prime interval under study. In particular 27 is composite and the interval from 13 to 27 contains primes.

In [the signed 100 calculation](../lagrange_1024_defect_golay_factors_signed_100_differential_20261212.md), $100=2^3(128/125)^{14}$ modulo 2047 and the negative multiplier lies outside the generated subgroup. That operation is multiplication on exponents. Translation by 100 does not even descend to the doubling orbits there. For example, 1 and 2 share an orbit but 101 and 102 do not. The operation studied here is **additive**. In its reverse direction we delete a marked vertex. The question is whether the same pattern of comparisons can implement the two additions, and what it costs to move between them.

## The marked object and the two possible starting cores

Take a tournament $B$ of old vertices, a fixed subset $M$, and an extra vertex $z$ beating exactly $M$. Write $C=B+z$, $H$ for the number of directed Hamiltonian paths, and
$$
P(C)=(H(B),H(C)),\qquad G(C)=H(C)-H(B).
$$
A step reverses one old arc in both boards. Thus all pairwise outcomes incident to $z$ stay fixed and there are no ties. The old vertices have no imposed order. We minimize over all orders, labels, masks and endpoint presentations. A mask and the old arcs are essential data even when the pair of integers is known.

Two facts give a finite certificate.

* By [THM-002, odd-cycle collections](../../../01-canon/theorems/THM-002-ocf.md), $G/2$ counts disjoint odd-cycle collections containing a cycle through $z$, weighted by $2^{k-1}$ for $k$ cycles. In particular $G$ is even, and deleting any set of old vertices cannot increase it. This last assertion uses positivity of the **marked** sum. Monotonicity of the two path counts separately would not imply it.
* Path counts multiply in the ordered chain of strong components. The two child counts are prime. Thus each child consists of a single nontrivial strong component with transitive singleton padding on the left and right. It contains $z$ because $G>0$. Stripping those singletons preserves $P$. The strong floors at orders 10 and 11 are 125 and 225, respectively, and are nondecreasing [THM-4744, strong inventories](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md). Hence the stripped **old** boards have at most eight and nine vertices respectively.

Enumerate old boards by ordered strong components, including singletons. Only strong counts 3, 9, 13, 27 are needed. Use the [target-capped strong-class generator](../chanpak_minimal_core_grammar_20261122/README.md). Starting at order five, the counts of old boards up to isomorphism are $1,2,3,4$ for 13 and $0,2,7,16,30$ for 27, through their respective cutoffs. Smaller orders contribute nothing. Try every mask, retaining strong children with $G=100$. Each side gives precisely one pair related by reversing every arc. Here is one representative on each side. A row uses bit $j$ when its vertex beats vertex $j$, numbered from zero.

| $P$ | Old rows | Mask $M$ |
|---|---|---:|
| $(13,113)$ | 62, 4, 24, 34, 10, 22 | 17 |
| $(27,127)$ | 4, 1, 34, 7, 15, 91, 31 | 21 |

Thus the core orders **including** the mark are seven and eight. Larger endpoint presentations have only the stated padding. The replay uses a first-vertex recurrence to compute path counts, independently of the marked-sum formula.

## The all-order obstruction

Here is a general way to certify that a component cannot escape a gain band $[a,b]$ with $0<a$ and $3a>b$. Start from a fixed marked block padded on either side by transitive singletons. Close under every internal old-arc reversal staying in the band, keeping the original block of labels even if a move destroys strong connectivity. For each resulting block test three kinds of reversal.

1. Put one singleton on the left and reverse a comparison with an old vertex of the block.
2. Do the same on the right.
3. Put one singleton on each side and reverse their mutual arc.

If all those gains exceed $b$, no padding can allow escape from this list while staying in the band. For any crossing, delete every exterior singleton except the participating ones. Marked-sum monotonicity bounds the full gain below by the tested gain. A reversal entirely within one padding chain either exchanges adjacent vertices, preserving transitivity, or creates a directed triangle. In the latter case the chain has at least three paths, so the new gain is at least $3a$ by multiplication. This proves the certificate by induction over **arbitrary walk lengths**.

At gain exactly 100, use labelled blocks. Here are the complete components on the original block, recording old counts. The second has two distinct vertices labelled 33.

    13 — 29             27 — 33 — 39
                              |
                         27 — 33 — 39

The three exterior minima are $(188,196,1264)$ for the first component and $(156,156,2096)$ for the second. Taking converses exchanges left and right. In particular the two paths in the second component give child counts $127,133,139$. If one also demands prime child counts at each step, the first change from 127 fails at $133=7\cdot19$ and that from 113 fails at $129=3\cdot43$.

For the lower bound on excursion, start on the 13 side with $[a,b]=[76,124]$. It suffices to close up to isomorphism fixing $z$, since every old-arc test and every exterior test is invariant under such relabelling. The closure consists of **229** pointed seven-vertex classes, none with $P=(27,127)$. The three minima are
$$
126,\qquad 134,\qquad 992.
$$
The least direct exterior crossing is unique among the tested representatives and choices of the touched vertex. It has $P=(19,95)\to(35,161)$, connecting to the [earlier 133 and 161 study](../chanpak_23_133_161_relay_20261204/README.md) by exact counts. The barrier follows since the next even deviation after 24 is 26.

The factor two has an intrinsic source. In the odd-cycle sum the budget is $G/2=50$. All deviations of at most 12 in this budget trap the walk. At 13 units the following explicit walk works. The equality of 13 with the initial old count is a property of these endpoints. No general doubling rule for arbitrary starting counts is asserted.

Use old rows $(126,68,88,98,74,86,0)$, mask 81. Reverse the successive pairs
$$
02,14,46,05,02,03,23,24
$$
where $ij$ denotes the unordered pair of old labels. The pairs $P$ are

    (13,113) (29,129) (29,103) (51,177) (49,129)
    (31,133) (39,139) (33,133) (27,127).

The half-gains reach both 37 and 63. To see why the least direct exterior crossing need not occur on an optimal walk, use $24,12,16,24,05,03,23,46,16$ instead. Its gains lie between 74 and 124 inclusive. It leaves the band first on the low side.

## Shortest walks pay more

Take the two stripped endpoint blocks inside the common labels. Any vertex outside both is on the same side of the mark at both endpoints. Delete all such vertices. On the remaining **old** labels the overlap identifies a subset of the six old vertices of the first block with a subset of the seven of the second. This partial bijection must preserve the mark's comparison bit. Every unmatched vertex is an exterior singleton in the other presentation, on the side determined by that bit.

For each of the four choices of core presentations, enumerate these partial bijections. Count disagreements of old arcs whose orientations at both ends are forced, ignoring free ordering among same-side exterior vertices. This relaxation is enough for a lower bound.

| Old labels in union | Partial matchings | Least forced disagreements | Multiplicity at minimum |
|---:|---:|---:|---:|
| 7 | 288 | 5 | 2 |
| 8 | 2016 | 6 | 8 |
| 9 | 3312 | 9 | 8 |
| 10 | 2160 | 13 | 6 |
| 11 | 636 | 18 | 4 |
| 12 | 84 | 25 | 6 |
| 13 | 4 | 30 | 2 |

At seven old labels the only padding in the union is one singleton, so all comparisons are forced. The two minimizers are converses. Use the same starting rows and mask 81 as above, with final old rows $(86,64,82,103,10,87,16)$. The five differing arcs are $03,05,12,23,46$. Every shortest walk changes each exactly once. Any deleted padding remains exterior throughout such a walk since it cannot use an additional reversal. Testing the $5!$ orders gives minimum worst deviation **34**, attained by $03,05,46,12,23$.

## Scope and replay

The numerical agreement between five differing arcs and five units of sibling loss is exact. The tournament problem encodes the two endpoint counts and the requirement of a common extension. It discards the intervening prime gaps, the no-skipped-prime condition, and the location of zero tolls. The old-arc walk is an auxiliary graph, distinct from the sequence of larger-parent choices. Consequently these bounds do not imply $x\ge3t$. A transfer still needs a rule from a full consecutive block to marked boards controlling both elapsed depth and accumulated toll.

From this directory run `python3 -B gilbreath_chanpak_100.py`. The [checker](gilbreath_chanpak_100.py) prints the two actual prime paths, the endpoint inventory, the component and boundary data, the partial matching table and the extremal walks. No search over unbounded padding is needed.
