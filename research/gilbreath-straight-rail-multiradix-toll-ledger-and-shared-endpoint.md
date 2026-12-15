# Multiradix toll ledger for a straight terminal prime rail

Extend the [straight-rail rank tariff](https://github.com/eliottcassidy2000/math/blob/c5042e961c0190ef02d395ccbaeb78ce090c32d8/research/gilbreath-straight-rail-prime-anchor-newton-block-tolls.md) using all L certified radix-L Pascal selectors, with P and L powers of two. Use its marked collar setup, n=s−e, straight-run length R≥1, and width w=P−e>0 at the first age of the run. Write C_m(u) for the Newton coefficient block in that setup. The selector with index c retains exactly the Newton blocks m≡c mod L. Full physical rank w at both orientations therefore forces **at least w nonzero blocks in each class** c. This charges the actual integer siblings on the run itself, not surrounding mass.

## Debit a bad block only once

Let A be the set of block indices floor(R/P),...,floor(n/P) that can contain an unread Newton coefficient. If a measured coefficient at position t* can differ by the single endpoint correction, also insert floor(t*/P) in A (as a set, not a multiset). Put A_c = #{a∈A:a≡c mod L}. The integer loss on this section obeys
    loss ≥ Σ_(c=0)^(L−1) max(0, P−e−A_c).
Indeed every nonzero block not in A contributes at least one *distinct observed odd sibling*. At each larger-parent step the actual sibling is the drop of marked height. A corrected coefficient and an unread coefficient in the same block cannot cost two directions. This formulation also clips the losses separately by class on very short runs.

On a straight route all the way from its starting row to the apex of the remaining triangle, R=n. For the potentially corrected orientation the observed sibling's right endpoint can first reach the corrected raw site only on the last comparison, so t*=n−1 if present. In the other orientation every sibling is uncorrected. Thus the universal debit is at most two and drops to at most one whenever n is not divisible by P. The respective tolls are at least L(P−e)−2 and L(P−e)−1. This uses the same Newton read as the earlier theorem; it does not treat a turned route as a straight one.

## Actual-prime certified scales

| width P | radix L | half-gap cutoff for the corresponding anchor | full straight toll at age zero |
|---:|---:|---:|---:|
| 1,024 | 4 | 4,246,562 | ≥4,094 |
| 1,024 | 8 | 8,523,297 | ≥8,190 |
| 4,096 | 2 | 33,675,955 | ≥8,190 |
| 8,192 | 2 | 134,482,470 | ≥16,382 |

The receipts are respectively [all four selectors](https://github.com/eliottcassidy2000/math/blob/8bc3b37fc651fb44be3318af34a5bb4684c878a3/research/gilbreath-all-four-pascal-selectors-three-trailing-blocks-and-loss-budget.md), [all eight selectors](https://github.com/eliottcassidy2000/math/blob/545ead392b657ae45d5e68e9cedbe1229fd44548/research/fermat-gilbreath-radix-eight-pascal-selector-cutoffs-20261215.md), [width 4096 alternate anchors](https://github.com/eliottcassidy2000/math/blob/a33c4dfe147bfd8f477e9edca162ec186ce792cc/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md), and [width 8192 alternate anchors](https://github.com/eliottcassidy2000/math/blob/39649bcfa9288ab9876c6e80122f4b1448aae7b2/research/gilbreath-two-selector-8192-physical-collar-mass.md). Thus the 8190-unit constraint already holds at roughly one quarter of the prior anchor cutoff, and the wider rank receipt doubles it at later depths. For a final straight section beginning at age e, substitute P−e for P only in the rank term, not in the block width.

This is a necessary lower bound inside a straight terminal chart. It does not rule out turns or prove an integer upper bound for the mixed collar.
