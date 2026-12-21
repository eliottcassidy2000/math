# Labeled cut-bank optima are not rigid once the active layers are wide

This answers the labeled rigidity question in [Shannon's two-comparison regime](https://github.com/eliottcassidy2000/math/blob/a67afed7c9f8bea93c223c44a8b3bdcd803a2b86/research/shannon-two-hidden-pairs-two-comparison-regime-through-120.md) without another matrix rank calculation. In fact one can perturb the symmetric bank without changing **any** transcript distances, including the slack comparisons.

## The alternating cube trade

Work with two unknown disjoint pairs. Fix a smaller cut side k<n/2 with k>=7, and choose seven disjoint labeled pairs of sites. Choose a disjoint fixed filler of k-7 sites. Form the 128 cuts that contain the filler and exactly one site from each of the seven pairs; assign coefficient +1 or -1 according to the parity of the number of second choices. This nonzero signed vector has total zero.

For any two candidate matchings, its separating bit is determined by the memberships of the at most eight endpoints seen by their union. For the binding families the Walsh degree in the site marks is at most **six**. Indeed, write X_a=(-1)^(number of endpoints of edge a in the cut). For a matching {a,b} its no-split bit is P_ab=(1+X_a)(1+X_b)/4. Separation of P_ab and P_cd is P_ab+P_cd−2P_ab P_cd. Degree eight can occur only for matchings with disjoint supports, by the endpoint count. So the seven-pair trade certainly preserves all comparisons except those on disjoint supports; to preserve all comparisons use **nine** disjoint pairs, k>=9, and a filler of k-9 sites instead. A function of at most eight coordinate marks leaves at least one pair entirely untouched. Pairing choices in that slot gives cancellation. This latter proof needs no expansion.

On a balanced layer k=n/2, the same nine-pair trade works provided k>=10: the nonempty fixed filler ensures no two of the 512 cuts are complementary, and separation is already complement invariant. All constructions need enough unused sites for the filler, which follows from k<=n/2. To keep just the *binding* comparisons unchanged, the seven-pair version suffices with a filler at balance (k>=8), because the binding comparison types each see at most six sites. In the balanced case k=7 one cannot use the empty-filler odd cube: its complementary signs cancel in the quotient.

## Consequence throughout the checked two-type regime

In every n=26,...,120 the smaller of Shannon's two optimal sizes is unbalanced and at least 9. Clear denominators in the symmetric optimum so every used cut has positive integer multiplicity. Add or subtract the nine-pair trade once on that smaller layer; the resulting bank is nonnegative, has exactly the same length and the same distance on every labeled pair of hidden matchings, and is not uniform. In particular this works at 26 directly: on its size-9 layer the 512 signed cuts use no filler, and no complements are identified inside that layer.

Thus the exact support by *size* and the complete labeled distance table still do not determine the bank. Nor are these alternative banks merely relabelings of the original: the original is invariant under all permutations. This supplies explicit nonuniform exact-attainers at the very same lengths as the symmetric integer attainer. It does not claim the minimum possible exact-attainment length in this regime.
