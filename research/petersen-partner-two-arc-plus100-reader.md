# Two arcs bridge 19 to 119 and 63 to 163, but the partner readings differ

Use the transitive tournament on 0,1,2,3 and mark arcs 02 and 13. Its four cases, with switches ordered 00,10,01,11, have sorted score sequences 0123,0222,1113,1122 and Hamiltonian path totals (1,3,3,5).

**The naked path total cannot see the interaction.** Its mixed difference H00-H10-H01+H11 is zero. This applies to *every* four-vertex two-arc cube visiting all four classes: normalize the transitive corner by its own order. Checking the 15 possible pairs among the six arcs then leaves just {02,13}. One quick check is to note that flipping a span-one arc stays transitive, spans-two yield the two 3-path classes, and span-three yields the strong 5-path class. To reach all four, neither single flip can stay transitive; among the three pairs of eligible arcs, only the pair of span-two arcs yields all four.

A named two-endpoint read sees the missing bit exactly. Count paths from 0 to 1 or from 2 to 3. The resulting four values are (0,1,1,0): precisely XOR. Neither endpoint alone works. In ordinary probability language, uniformly randomize the two switch settings conditionally on their XOR. Each individual switch is fair for every XOR law, so the named read changes with the alternating partner signal while both one-switch reports stay fixed.

## Physical +100 charts
Add labels 4,5,6,7. Among comparisons touching at least one of these labels, orient upwards except at the listed arcs (write ab for b->a):
- 19 to 119: 14, 15, 16, 17, 24, 25, 27, 34, 35, 37, 45, 47, 56, 57, 67. The four Hamiltonian path totals are (19,123,23,119), with mixed difference -8.
- 63 to 163: 05, 16, 25, 26, 35, 36, 46, 47, 56, 57. The four totals are (63,103,109,163), with mixed difference +14.

The old four-vertex chart and every comparison outside its two marked arcs are fixed. Flipping both marks gives +100 in both boards, but the irreducible two-mark coupling has opposite signs. Under a shift delta of the probability that XOR=0 with uniform conditional choices of settings, the expected total shifts by delta times half the mixed difference: -4 delta versus +7 delta. Thus the same +100 diagonal does not determine the missing partner response. For a partner gap with absolute bias 1/12 this means absolute expectation differences 1/3 versus 7/12, using this explicit encoding; it is not a claim identifying the scalar shift with a zeta value. The 163 here is a path count, not a proof of any relationship to the Heegner-number pi formulas.

Appending source or sink vertices leaves all four counts unchanged. Taking an ordered join with any fixed tournament of count h multiplies the entire four-vector by h, yielding true two-mark +100h families with hidden contrasts -8h and +14h, not a universal selector. In particular the two-mark construction does not resolve the full Chan–Pak problem.

Run the companion replay for exact subset-DP verification.
