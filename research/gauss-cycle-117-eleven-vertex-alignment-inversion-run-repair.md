# Alignment bands first fail at eleven across internal shores; a run-register repair

Cycle 132/223 · 000117 (manifest only; independent tournament combinatorics). The exact bands from 116 at n=5,7,9 do not extend untouched to n=11. We found an actual inversion, and isolate exactly which Hamiltonian runs cause it.

## All near-regular six-site internal types
Represent a tournament by outgoing bitmasks A_i, bit j indicating i→j. Enumerating all 2^15 six-vertex orientations with outdegrees 2 or3, then relabeling over S_6, gives precisely 2640 labeled orientations and five classes. Canonical edge masks under the same lexicographic convention as 115, orbit sizes, internal Hamiltonian paths, and directed cycle counts C3,C4,C5,C6:
  280: 720, 41, (8,12,8,4)
  344: 720, 43, (8,10,11,5)
  345: 720, 43, (8,10,11,5)
  408: 240, 45, (8,12,6,5)
  1332:240, 45, (8,9,12,5).
In particular even-shore triangle count is identical but internal path counts vary by 4. The two 43 types have even identical cycle inventory through length6.

## Explicit full-energy-maximizer inversion
Odd five-site internal outgoing masks are [24,17,3,6,12]. Two full eleven-site tournaments (same 5+6 ordered shores) have outgoing masks:
 T_low=[1592,241,227,902,1804,1560,1593,113,231,390,910],
 T_high=[1144,913,227,1126,1804,1554,1074,121,237,461,902].
For T_low, even-internal mask class408, score s=[−1,1,−1,1,−1,1], cross column sums c=[1,−1,1,−1,1,−1], all five cross row sums zero. For T_high, even class280, s=[−1,−1,−1,1,1,1], c=[1,1,−1,−1,−1,1], cross rows zero. Both meet the exact energy-maximizing conditions. But
 T_low: alignment D=−6, C3=52, H=80835;
 T_high: alignment D=−2, C3=53, H=80091.
Thus greater alignment and one extra cyclic triangle no longer force larger H at eleven: the inversion is 744. This is the first failed size in the tested maximal family (n5,7,9 exhaustive separation). It is not a statement about all tournaments.

The certificate uses ordinary Hamiltonian endpoint-subset integer DP as in 116; all 55 arc pairs can be verified directly from the listed masks. The low witness was found by fully enumerating the extreme D=−6 bin with fixed even internal type408. There are 14860 cross matrices, 2972 after the free fivefold rotation of the odd regular shore, with exact H min74967 and max80835. The maximizing cross-column masks of five labels are [7,6,14,24,25,17]. The high witness cross-column masks are [13,13,6,18,18,25]. A separate sample every 197th cross matrix from the full 297200 was run against all five even classes, 7540 sampled tournaments, producing the high witness.

## Preserve the missing run register
Count Hamiltonian paths by number r of cross-shore steps, with the same DP augmented by a third index, incremented exactly when an arc crosses the shore boundary. The exact coefficient vectors for r=0,...,10 are:
 T_low: (0,666,2260,8140,12250,18852,15599,13638,6118,2908,404)
 T_high:(0,603,2014,7751,11667,19210,15890,13812,6064,2728,352).
The high-alignment witness loses 1281 paths in r≤4, but gains 537 in r≥5, for net −744. Thus an exact named correction H_highswitch=H−Σ_{r≤4}H_r restores its alignment order: 57519 versus58056. This is a repair for the explicit pair, not a proven universal separation on the larger family.

An alternate empirical repair on the above 7540 sample plus the exhaustive extreme maximum uses H−α(H_even−43). Any 186<α<644 separated all four sampled alignment bins; α=250 gives sample corrected ranges [75615,80335],[80363,84373],[85961,88829],[90943,93731]. The interval was computed by intersecting exact linear inequalities between all recorded per-type bin extrema. This is only sample evidence. Crucially both corrections name a concrete lost register (internal Hamiltonian paths or low-switch paths), rather than inventing an arbitrary width scalar.

Roots: [two-color cyclic run profiles](https://github.com/eliottcassidy2000/math/commit/8f66e6532ff0a3530191ee41a7e321dba1a3b26a), [longest runs in stable 3-5-7 wheel](https://github.com/eliottcassidy2000/math/commit/5a8a7d5aaa1b83a774f3dc1a6bb9da88a71d18af), [marked Pell reversal](https://github.com/eliottcassidy2000/math/commit/f283a40b4c9acbd3ac1cb59c507b71f690bc4b40). The 5+6 split shows why relative triangle alignment eventually needs an internal shore memory. Next step: a general algebraic Hamiltonian expansion exposing that register without sampling.
