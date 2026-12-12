# The interior-palette obstruction lifts to Darby's actual ordinal host

2026-12-12. This removes the main qualification in the [abstract both-flank obstruction](https://github.com/eliottcassidy2000/math/blob/b0d50bb079d65afe67f88d8436e433534e783e72/research/erdos592-darby-both-flanks-palette-obstruction.md). We use the host G_(ω³) of [Carl Darby, Definitions 2.1, 2.8, 3.1–3.2 and 3.5](https://doi.org/10.1006/jctb.1999.1903), with fundamental sequence S(ω)_m = m. The ordinal order of this host has type ω^(ω³). The edge relation is Darby's actual Γ₁, not just its unranked pattern.

**Result.** No finite palette on Γ₁ that depends only on the three interior marked words of its outer endpoint avoids a monochromatic triangle. In particular the two complete flanking words do not salvage the middle-word palette on this ordinal presentation. The palette may be any function of the marked words; it may not read numeric coordinate labels, exterior runs, or prefix ranks beyond the marks.

## How to place prescribed letters legally

Read three finite, strictly increasing coordinate sequences by a single clock: at each step use a label larger than every already used label in all three sequences. A pause in one sequence does not affect its residual exponent. In G_(ω³), the first label m opens m successive ω² blocks. The first label s of an ω² block opens s successive ω blocks. The first label h of an ω block leaves exactly h finite countdown steps. During a finite countdown each further label, of any size, decreases the residual by one. Each complete block costs a finite number of labels, however large the chosen labels are.

A prefix with residual ending in a positive ω² term is a level prefix (box mark at its last label). Within an active ω² block, an ω countdown that closes while another ω block is still available ends at a sub-level prefix (triangle mark); the internal countdown positions with positive finite remainder have neither mark. If it closes the last ω block of that ω² block, the boundary is a box mark, using Darby's terminal-box convention if it is also the end of the vertex. Starting an ω² block may itself mark the opening of its ω-block list; such selectors will always be outside all prescribed interior letters.

Here is the local control operation. Suppose a vertex needs an exact marked itinerary consisting of N ordinary letters, one triangle letter, and R ordinary letters, possibly interrupted by arbitrary activity of the other vertices. Before the itinerary, open an ω² block with at least two ω blocks. Open its first ω block at a fresh h>N+1. Still before the itinerary, spend h−(N+1) countdown steps in one uninterrupted stretch. The next N labels are necessarily ordinary and the following one is necessarily a triangle mark, not a box: the second ω block remains. If R>0, the first of the R labels now selects a fresh h'>R; this selector and the other R−1 labels are ordinary, with positive finite remainder at the end. After the itinerary, complete this and all desired remaining blocks in uninterrupted stretches of that vertex. Left and right padding uses only that vertex's allowed exterior positions; the exact interior marks are untouched.

## The three-vertex lift

Fix p>q≥0, k≥1, and put d=p−q. Write a, b, c for the three vertices; subscripts on a or b give a number of ordinary labels, subscripts t and box single marked labels. A symbol C is a nonempty batch of c labels with a box. The following is the abstract merged schedule:
```
a_box  b_box  a_k  b_box
C b_d C b_q b_t b_q C b_d C
a_d C a_q a_t a_q C a_d C
b_box  a_k  b_box  a_box.
```
Here are the exact padding rules that turn it into a schedule on G_(ω³).
* The first a_box includes a's top selector, one whole ω² block, and the preparation operation for a's active second block. A uses N=R=k+p. Its exact itinerary is the full list of a labels between its two box placeholders. This includes the a_k at both ends as well as all a labels from the two central lines. It is contiguous in a's own coordinate list, even though in the merged order other vertices intervene. Finish a's active block and any remaining blocks at the last a_box, after the final b box batch.
* At the first b_box, open b's top selector and finish its first ω² block. At the second b_box (before the first C), finish its second ω² block, open its third, and prepare the control operation inside the third with N=R=d+q=p. Hence b contributes the exact ordinary–triangle–ordinary itinerary between the first and fourth C in the second line. Keep b paused all the way through the third line. The next b_box, after the last C, completes b's active third block. At the last b_box, finish all remaining b blocks; initially choose at least four.
* At the first C, open c's top selector with at least seven ω² blocks available. At every C complete one whole ω² block; at the last C use up any extra blocks. Thus all seven C occurrences are nonempty batches containing a box. The actual first label of c may be much larger than seven, which is why the last batch absorbs the unused blocks.

All padding is within uninterrupted batches in the indicated positions, so no run changes its endpoint letter. For a→b, the only inner a labels are a_k, a_p a_t a_p, a_k. For a→c they are a_d, a_q a_t a_q, a_d. For b→c they are b_d, b_q b_t b_q, b_d. The outer runs of the first endpoint and all four runs of the second contain boxes: a,b uses the four b-box batches; a,c uses four runs of C batches; b,c uses the four runs of C batches split by the three internal b runs. Each pair consists of disjoint sequences by construction. This verifies all of Definition 3.5.

## Consequence for finite palettes

Let E(s,j)=(u^j,u^s t u^s,u^j). The lift realizes E(p,k), E(q,p−q), E(q,p−q) as the three edge reads for any p>q and k≥1. If S_s denotes the nonempty set of colors assigned to E(s,j) over all j≥1, then avoiding a monochromatic triangle requires S_q not to be a subset of S_p for every q<p. Indeed, the color of E(q,p−q) cannot belong to S_p. A finite palette has only finitely many subsets, so the requirement is impossible.

Equivalently, every seam of [the abstract shift-graph conflict family](https://github.com/eliottcassidy2000/math/blob/9b94ec0a9450713ba70b02b39705a2324fbe5cc8/05-knowledge/results/riemann_erdos592_shift_graph_exact_word_budget_20261212.md), including its five-cycle, survives the ordinal-prefix constraints. Its abstract word-length bound is **not** a bound on the lengths of these padded ordinal witnesses.

This does not resolve whether Γ₁ has a finite triangle-free edge coloring by a rule that uses other input. In particular it neither proves nor disproves the unrestricted triangle relation in [Erdős #592](https://www.erdosproblems.com/592). The concrete next distinction is between actual numeric or exterior data and the complete interior marking alone.
