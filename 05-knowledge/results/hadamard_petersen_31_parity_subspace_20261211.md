# Petersen supplies the 31-parity board after one guard bit

The [complete cycle-space classification](hadamard_blue_complete_parity_circuit_classification_20261211.md) stops at \(K_{3,3}\) and 15 parities. Here is a different exact statement: if just **one extra ambient bit** is allowed, the Petersen graph carries all 31 nonzero parities of a genuine rank-five linear subspace. This is not the affine diamond bank; the zero word is physical and the selected circuit labels are closed under XOR (with zero adjoined).

## One pentagon is the guard

Draw the Petersen graph with outer rim \(0,1,2,3,4\), inner step-two pentagram and five corresponding spokes. Let \(C\) be the outer rim. The full binary cycle space has dimension \(15-10+1=6\). Define
\[
 W=\{F:\ F\text{ is Eulerian and }|F\cap C|\equiv0\pmod2\}.
\]
This is a hyperplane because the outer rim itself has odd length. I claim all 31 nonzero words in \(W\) are single circuits.

Any disconnected nonzero Eulerian word in this cubic graph would consist of at least two disjoint circuits. Girth five and ten sites force exactly two pentagons using all the sites. Its complement is a perfect matching \(M\). Such a matching uses an odd number of spokes: after removing their endpoints the unused vertices on each rail must be paired internally. If there were three spokes in \(M\), the remaining two indices would be both adjacent on the outer rim and adjacent on the inner pentagram, which is impossible. So \(M\) uses one or five spokes and respectively two or zero outer rim edges. It follows that \(|F\cap C|=5-|M\cap C|\) is odd. The guard excludes every disconnected orbit word, while leaving the other 31 in one linear space.

Subdivide each edge once so each retained circuit is induced. Then use the [physical triangle-overlap construction](hadamard_blue_tournament_exact_mirror_xor_20261211.md). It gives 25 marked mirror orbits (and an explicit 90-vertex tournament with the earlier construction). Fair independent link signs project to five uniform independent parity bits. Each of their 31 nonzero linear forms is the output of one circuit reading, in the sense that the normalized marked reading is \(1+(-1)^{\text{form}}\). The sixth ambient bit is the room needed to reject disconnected words; the marking does not control the unselected odd cycles of the tournament.

## What is sharp and what is only counted

A reduced connected cubic carrier for a rank-five subspace has cycle rank at least five, thus at least eight cubic vertices. At equality it would have to use its full cycle space, already ruled out by the complete classification. Therefore at least ten cubic vertices are necessary, and Petersen attains this. The claim is about the number of cubic junctions, not a global lower bound for every induced implementation's marked size.

Exact replay of all \(2^{15}\) edge subsets finds 63 nonzero Eulerian words, six disconnected, and 31 guard survivors: six pentagons, fifteen octagons and ten nonagons. It also finds that all fifteen original edges are chords of some surviving circuit; subdividing each once really is necessary in this particular Petersen chart. Of \(2^{15}\) candidate mod-two guards, exactly 1,024 reject all six disconnected words, hence precisely two distinct nonzero guards modulo the 512 cuts. The outer and inner pentagons give these two distinct restrictions; they differ, for example, on the outer pentagon. The matching argument establishes existence independently of the replay. For background on positive cycle spaces in signed Petersen graphs see [Thomas Zaslavsky's treatment](https://people.math.binghamton.edu/zaslav/Tpapers/petersen.pdf); the construction here uses the guard as a physical tournament readout.
