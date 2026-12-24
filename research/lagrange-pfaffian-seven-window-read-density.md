# An all-order Pfaffian witness needs at least 37(n−6)/30 positional chords

Extend the [order-six and order-seven minimal chord banks](https://github.com/eliottcassidy2000/math/commit/c9f1c3bef3e1d617f967a6d9e1953c18d16b5b20). For fixed positional banks evaluating the alternating Hamilton-path witness, call a chord long at span ≥3 and far at span ≥4. Every seven-consecutive-position window needs:

1. At least five internal chords in total (the prior lower bound).
2. At least three internal long chords, even if all distance-two chords are supplied.
3. At least six internal chords when there is no internal far chord.

As before any block of seven sites can be padded with transitive sources and sinks whose observed crossing arcs are forced forward and whose added Pfaffian pivots are units. Thus finite obstructions transfer to every window. The real-weight reductions apply without a pointwise weight bound.

## Exact extra banks checked

Use the same 456 unlabeled seven-vertex representatives and fraction-free row elimination as the [prior census](https://github.com/eliottcassidy2000/math/commit/c9f1c3bef3e1d617f967a6d9e1953c18d16b5b20). In the universe of fifteen nonconsecutive position pairs, five have span two and ten are long. Give the observer all five span-two chords and any two long chords; all 45 augmented systems are inconsistent. This also rules out smaller long banks by monotonicity. For the no-far condition there are nine candidate chords (five of span two and four of span three). Check all 126 five-element banks from these nine; each exact real system is inconsistent. Separately, the full nine-element radius-three bank is consistent over the rationals by the same integer rank elimination; the obstruction is to five reads, not to radius three itself. No bounded witness is claimed for that nine-read bank.

## Sum the windows

Put w=n−6 and let C_d count all read chords of span d. A span-d chord occurs in at most (7−d)_+ windows. Conditions 1 and 2 therefore give the first two inequalities below. By condition 3 every seven-window has at least six in the sum of all its chords and its far chords: without a far chord it has six actual reads, and with a far chord it has at least five plus that extra unit. This gives the third inequality:

    5C₂+4C₃+3C₄+2C₅+C₆ ≥ 5w,
        4C₃+3C₄+2C₅+C₆ ≥ 3w,
    5C₂+4C₃+6C₄+4C₅+2C₆ ≥ 6w.

Multiply them by 7/60, 1/20, 1/12 respectively and add. The left side is C₂+C₃+C₄+(2/3)C₅+(1/3)C₆, bounded by the total number of reads. The right side is 37w/30. Taking the ceiling gives a genuine all-order lower bound. It does not claim that an all-order bank attaining that density exists.

The [Plasma unmarked-block argument](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L1259-L1303) is another place where a local width count must charge repeated appearances explicitly. Its digit-change charge and the chord-span charge here are separate arguments and give no Collatz convergence claim.
