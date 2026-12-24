# An all-order Pfaffian witness needs at least 27(n−6)/20 positional chords

Extend the [order-six and order-seven minimal chord banks](https://github.com/eliottcassidy2000/math/commit/c9f1c3bef3e1d617f967a6d9e1953c18d16b5b20). For fixed positional banks evaluating the alternating Hamilton-path witness, call a chord long at span ≥3 and far at span ≥4. Every seven-consecutive-position window needs:

1. At least five internal chords in total (the prior lower bound).
2. At least three internal long chords, even if all distance-two chords are supplied.
3. At least six internal chords when there is no internal far chord.

As before any block of seven sites can be padded with transitive sources and sinks whose observed crossing arcs are forced forward and whose added Pfaffian pivots are units. Thus finite obstructions transfer to every window. The real-weight reductions apply without a pointwise weight bound.

## Exact extra banks checked

Use the same 456 unlabeled seven-vertex representatives and fraction-free row elimination as the [prior census](https://github.com/eliottcassidy2000/math/commit/c9f1c3bef3e1d617f967a6d9e1953c18d16b5b20). In the universe of fifteen nonconsecutive position pairs, five have span two and ten are long. Give the observer all five span-two chords and any two long chords; all 45 augmented systems are inconsistent. This also rules out smaller long banks by monotonicity. For the no-far condition there are nine candidate chords (five of span two and four of span three). Check all 126 five-element banks from these nine; each exact real system is inconsistent. Separately, the full nine-element radius-three bank is consistent over the rationals by the same integer rank elimination; the obstruction is to five reads, not to radius three itself. No bounded witness is claimed for that nine-read bank.

## Sum the windows

For n≥7 let M be the total number of chord reads and L the number of long chords. A length-d chord is included in at most 7−d seven-windows when d≤6, and none otherwise. Therefore condition 2 gives 4L≥3(n−6). Conditions 1 and 3 together say that in every window the number of contained chords plus the number of contained far chords is at least six. Summed over all windows, a span-two chord contributes at most five. A span-three chord contributes at most four. A far chord contributes at most 2(7−d)≤6, with span four costing six, so this last bound alone does not give 5M−L.

Instead, count just one extra unit per far-occupied window, distributed among the far chords it contains; a span-four chord can still carry up to three extra units. Thus the safe aggregate is
    6(n−6) ≤ 5M + F4 − L3 − L5 − 3L6 − 5L7+,
where the subscripts count chords of the indicated spans (L3,L5,L6 exact, L7+ spans ≥7) and F4 is the number of span-four chords. Combining this with the separate long-chord incidence constraint alone does not justify the headline 27/20 coefficient. A valid stronger bound follows by using condition 2 and the minimum total condition 1 only:
    5M − L ≥ 5(n−6),      L ≥ 3(n−6)/4,
so M ≥ 23(n−6)/20. This is the certified global linear lower bound from these conditions; the stronger proposed 27/20 bound is not established by this ledger.

The [Plasma unmarked-block argument](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L1259-L1303) is another place where a local width count must charge repeated appearances explicitly. Its digit-change charge and the chord-span charge here are separate arguments and give no Collatz convergence claim.
