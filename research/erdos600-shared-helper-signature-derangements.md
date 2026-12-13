# Compressing the shield's page helpers does not remove its cheap repair

Start with the [shared-helper grid shield](https://github.com/eliottcassidy2000/math/commit/6f19ca63d8d8292fbc06c9a1790237bc708b809a) and the [private-helper cycle repair](https://github.com/eliottcassidy2000/each-problem/commit/475b482d76824e404ca1d90ef18a1bdbd467f356). The independent stars block internal additions by giving missing pairs many old witnesses. The new question is whether sharing the supporting helpers, potentially among many witness stars, removes the exterior move. In the balanced digit construction it does not: all of the original shared-helper incidence count is still available as a gain, without any deletion.

## A signature-reuse lemma

Take a set of independent marked tips X (other edges outside the helper layer may be present). In a layer let W be independent witnesses and Y be independent helpers; no other helper neighbors are allowed except these witnesses and marked tips. Each helper y is joined to the endpoints of an induced matching in the original W–X incidence graph. Denote its witness set by S(y) and the tip matched to w∈S(y) by x_w(y). Every witness–tip incidence in the layer has exactly one helper. The resulting full host is one-page, as in the digit construction.

Partition helpers by their exact witness set S(y). In each class of size at least two, choose a derangement π and insert
```
y -- x_w(π(y))     for each w∈S(y).
```
All these additions are legal at cap two. They gain **the number of old incidences supported by nonsingleton signature classes**. If all nonempty signatures repeat, this is the exact maximum number of insertions in the layer's tip–helper-only menu. With q possible witnesses, at most q·2^(q−1) incidences can have singleton signatures, even for irregular sharing.

**Checks.** The new target for y at w is not one of y's old targets. It differs from x_w(y) since each incidence has a unique helper, and cannot coincide with x_{w'}(y) for w'≠w since that would put a cross incidence into y's original matching. Among the witnesses adjacent to y the new target sees exactly w, because π(y) has the identical signature and an induced matching. Neither another tip nor another helper can be a page, by independence; all other exterior vertices are outside the helper's neighborhood. Each new edge therefore has exactly one page. The old edge y–w gains one page for each w being used, and the old edge w–x receives one additional page from the unique predecessor of its helper under π. All other old edges retain their original pages. The same reasoning works across disjoint witness/helper layers even if they share tips. For the upper bound, each new edge must use at least one old helper–witness edge as support; each such support has only one additional page. There are exactly as many such edges as original supported incidences.

## Apply to the balanced digit shield

At a fixed digit position and a fixed copy index, list each digit group's marked tips in arbitrary order. Helper i supports the i-th tip from every group whose size exceeds i. Its signature depends only on this position i. In the shared-helper construction each group size is a multiple of v, the number of tips per shore label; hence each occurring signature repeats at least v times. (Equivalently, derange only within groups of consecutive helper indices of equal signature.) For a grid with h,b≥2, both axes have v≥2. Write L_A and L_B for their digit lengths and K for the number of witness copies. The exact gain in the combined shared-helper tip menu is therefore
```
K · hb · (L_A + L_B).
```
The grid and its old shield incidences are untouched, and no private root helper is needed in this move. Smaller exterior **vertex** cost did not cause a smaller repair **edge** budget. This excludes this explicit compressed shield as a growing bounded-gap extremizer. It does not imply that an arbitrary exterior supporting the same grid has repeatable signatures, independent tip layers with the required guards, or any analogous augmentation. The unrestricted Erdős #600 problem remains open.

## The smallest-alphabet, linear-size shield has the same weakness

The [middle-layer shared-support construction](https://github.com/eliottcassidy2000/math/commit/d7a69230b6e56fe51c4d7666292a1911c47e02b9) uses a smaller pool than the digit model and has only O(hb) exterior vertices for one witness per missing pair. For each row-side helper color S=V_i−{v}, its assigned witness set consists of v with S∪{v} an actual row code. This set is **independent of which column** supplied the helper. Thus each nonempty row-side helper signature repeats at least b times. The column-side signatures repeat at least h times. Both statements also hold separately in each disjoint copy of the construction.

Let N_A and N_B be the sizes of the two active alphabets, and w_A=floor(N_A/2), w_B=floor(N_B/2). Derange copies across columns on the row side and across rows on the column side. The exact achievable gain in the combined tip-helper-only menu is **hb(w_A+w_B)** per copy. This is of order hb(log h + log b) as the shores grow, even though the total extra vertices are only of order hb. Every new spoke can still be charged to a distinct old helper–witness incidence, so this saturates the menu. The smallest address pool, the linear number of support vertices, and a large exterior repair are all compatible in the same explicit graph.

This extends the [digit fiber repair](https://github.com/eliottcassidy2000/each-problem/commit/00e7e8852ebd653cc05c8fbbfb78ada56b5fc83f) to genuinely overlapping address sets. A tip in the middle-layer model can have many witnesses at once; the induced matching and equal helper signatures, not uniqueness of the tip's witness in the layer, make the operation safe.
