# Mixing fixed parity and carry reads protects one fault in eight or thirteen questions

For the named twelve-packet Latin readout, keep the owner-pair assignment and the named degrees as in [the parity-only budget](https://github.com/eliottcassidy2000/math/blob/294e918bd48d0222f4ef87833c4c7f8d5ce981f5/research/moore57-six-star-latin-optimal-noisy-parity-read-bank.md). We want **absolute directions**, not just modulo common reversal, after one wrong binary report. Allow a fixed bank of parity and carry queries at distinct pooled grid positions. The exact minimum is **eight** for the three-direction punctured carrier, and **thirteen** for the six-direction full carrier. On the full carrier this saves five over [the eighteen fixed carry-only reads](https://github.com/eliottcassidy2000/math/blob/6995e5492b8e0d81464ffa74cdb2039b9d9800e5/research/moore57-latin-carry-one-fault-sharp-eighteen.md). It is a local readout theorem, not a constraint on physical grid edits or Moore-57 existence.

Use the established read model: a nonconstant pooled query is taken at a named triple, at the label of two stars from different bundles. Its ordinary count is the sum of two chosen literals in the direction bits. Its parity is their XOR, equivalent to the unsigned XOR up to a fixed complement; its carry is their AND. The three-direction model has one bit per bundle; the full model has two bits in each bundle. Each pair of bits from different bundles is available. Constants are useless for separation.

## Lower bounds by single flips and reversal

Let n be the number of direction bits, P the number of parity reads, and C the number of carry reads. Correction of one wrong report requires Hamming distance at least three. For each i, average the distance between x and x flipped at i over all x, and sum over i. A parity read contributes 2 (one for each of its endpoints); a carry contributes 1 (one half at each endpoint). Hence
```
2P+C ≥ 3n.
```
For x and its simultaneous complement parity contributes zero and a carry distinguishes exactly half the states, so C≥6. With n=3 these inequalities already give P+C≥8. With n=6 they give P+C≥12.

Suppose equality at 12 when n=6. Necessarily P=C=6. The total single-flip average attains 18, and every individual single-flip distance must therefore equal three at **every** x. For a fixed bit i, the carry contribution of any other bit j to its single-flip distance depends only on the value of j. Since those values can vary independently, that contribution must be constant. Applying this to both bits of each logical edge, the 2×2 multiplicity matrix of carry literal choices on that edge has equal row sums and equal column sums. Its two diagonal counts are equal, and its two antidiagonal counts are equal. Therefore every simultaneous complement distance, summed over edges, is even: on each edge either the two diagonal types or the two antidiagonal types distinguish. To correct one error that distance must now be at least four, contradicting its average C/2=3. Hence thirteen is necessary.

## The two optimal banks

Four carry queries testing all four literal pairs on an edge AB give the one-hot code for those two bits. They contribute distance two whenever A or B changes, zero otherwise. Two further carries on CD, namely tests (C=0,D=0) and (C=0,D=1), contribute distance at least one when C changes.

- **Three directions.** Use A,B,C in the three different bundles, and D=A. Take the six carries above and the two parity edges CA and CB. If neither A nor B changes but C does, both parities and the second carry pair distinguish. If some but not all bits change and an A or B changes, the tree supplies at least one parity distinction and the one-hot bank supplies two. If all bits change, the one-hot bank and the second carry pair suffice.
- **Six directions.** Label bundle pairs {0,1},{2,3},{4,5}, and set A=3, B=5, C=1, D=2. Take the six carries above and the seven parity edges
```
02, 03, 04, 05, 12, 14, 24.
```
The parity graph is connected. Every nonempty proper change meeting {3,5} is seen once by a parity cut and twice by the first carry bank; the full complement is seen by the two carry banks. For changes avoiding {3,5}, use the induced graph on {0,1,2,4}, which is K₄ minus edge 01, with two outside spokes incident to 0. Any nonempty cut subset of this four-vertex set has at least three parity edges unless it is the singleton {1} or the whole four-set; those two have cut size two and contain C=1, so the last carry pair adds one. This proves distance at least three without an optimization search.

The queries are available at **distinct physical grid positions**. For the one-hot bank use the four star-pair choices at one suitable triple. On CD two star-pair choices give the carries; if CD is also a parity edge, choose its parity from a third star-pair choice at that triple. Other logical edges do not reuse any of those positions. In the full Latin table each cross-bundle pair of direction bits is represented at some triple, since its pairs of named packets occur there. In the punctured carrier a single triple realizes all three bit pairs.

Archive transfers: [absolute carries versus the parity cut law](https://github.com/eliottcassidy2000/math/blob/6995e5492b8e0d81464ffa74cdb2039b9d9800e5/research/moore57-latin-carry-one-fault-sharp-eighteen.md), [typed contact distance of the double-C₈](https://github.com/eliottcassidy2000/math/blob/330124685f164dfd991c77306108fbe04b08b841/research/moore57-double-c8-noisy-typed-contact-exact-tariff.md), and the [separate-bank distance-ten proof](https://github.com/eliottcassidy2000/math/blob/4db5f4880f45c4b9dcfa16ed732531372f8c6d0a/research/weil-moore57-two-margin-code-distance-ten-and-mixed-mask-defect.md). Here a tight single-flip budget forces a symmetry that makes the reversal distance even; the last read is needed to escape that obstruction.
