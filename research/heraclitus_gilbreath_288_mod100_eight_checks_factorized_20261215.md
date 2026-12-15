# Eight named mod-three checks certify the 288-gap folded profile

**Finite exact.** Keep [Cauchy's two exterior labels and ordered mod-100 chart](https://github.com/eliottcassidy2000/math/blob/d411b55be90be820373947b731acaa70868ec192/research/gilbreath_288_mod100_twelve_named_mod3_two_rows.md), at source offsets −248…+136 from the right end of the actual 288 gap (1294268779). Retain mod-three nondivisibility at only

    −157, −139, −136, −2, −1, +2, +3, +101.

Drop −159, 0, +1 and +103. The raw lift count increases from 60 to **124,215**, but the **whole depth-245 strip still has exactly two rows**. One is the actual row (9,555 lifts), and the other is bounded by two (114,660). In particular, every contained cap-four, cap-six or cap-eight return profile valid for the actual row works for all these lifts. No donor size, exact donor endpoint, folded magnitude or comparison sign is supplied. Eight is a sufficient bank; no minimum for the folded question is asserted.

## Exact independent sectors, at the level of live comparisons

The [replay](https://github.com/eliottcassidy2000/math/blob/06c13adcd66e0ab23d0b78b56170b175573a5445/04-computation/heraclitus_gilbreath_288_mod100_eight_checks_20261215.cjs) computes all allowed labels, first with the arithmetic constraints and then with forward/backward order pruning. The exact slots separate the remaining choices into three independent intervals. The first interval intentionally merges two raw variation runs, since their moving supports do meet. For each interval, vary only that interval against the actual tape:

| Variable interval | Input count | First common actual row, if before depth 245 | Result at depth 245 |
|---|---:|---:|---|
| −247…−137 | 273 | 130 | actual |
| −1…+2 | 13 | — | 1 actual, 12 the same cap-two row |
| +102…+135 | 35 | 107 | actual |

The product 273·13·35=124,215 agrees with the independent increasing-label count. Only **321 component words** are replayed. For each depth before 245, mark the union of possible differing cells for each component. No gate has parent positions touched by two distinct components. Consequently one can superpose the component differences without a cross term: inductively the two parents of any gate are either unchanged or match the corresponding parents from the same single component replay. Its output then does too. The computed resets justify this criterion even when naive light cones overlap. At depth 245 only the center can contribute a difference, so every continuation within the shorter band comes from one of the two rows exactly.

This preserves [Littlewood's local return prices](https://github.com/eliottcassidy2000/math/blob/f6e14e56ff28fc3b93db8dcee58ccc4f5ba96d12/research/gilbreath_288_mod68_three_caps_two_anchor_certificate.md) wherever their cells are contained in this raw strip. It does not certify later prime windows or improve a uniform cap. The earlier twelve-check statement is still sharp for the specific stricter goal of reproducing the whole raw 60-lift family; the added lifts here are intentional.
