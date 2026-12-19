# Independent reset splices force rank, not just raw address coverage

[Heraclitus's reset frontier](https://github.com/eliottcassidy2000/math/blob/496f992e069eb0697cc68e34617a2e5d378bf1d4/research/heraclitus-gilbreath-eight-nine-rows-sharp-reset-read-frontier.md) prices individually addressed bits. When arbitrary XOR reports are allowed over the same off-wall cells, most of those exact costs **do not drop**:

| Target binary row | Eight supplied rows: XOR reports | Nine supplied rows: XOR reports |
|---|---:|---:|
| 81 | 0 | 0 |
| 80 | 2 | 2 |
| 76–79 | 3 | 2 |
| 74–75 | 4–5 | 3 |

The arithmetic startup bank remains fixed as in the source. Reports may combine bits from different append intervals and may arrive after the target row. These are full-panel bounds.

## Why XOR cannot combine independent defects

Take exact alternative tapes that begin and end at the genuine retained integer diagonal on disjoint append intervals. Each obeys the base observations, and each creates a nonbinary cell at the target depth. When necessary, nonbinary behavior at a later depth forces an earlier row to be nonbinary by contrapositive of binary propagation; the fixed startup certifies the intervening wall.

Because the intervals are disjoint and both ends match, any subset of the alternative tape segments can be spliced into one common tape. The complete bit discrepancy of the resulting observed panel is the XOR of the chosen individual discrepancy vectors: on each distinct interval it equals only that segment's vector. At or above depth 83 the individual splices already agree with the true tape, so the vectors have no additional overlapping support there. Every nonempty subset is still nonbinary at the target: a chosen segment's target-depth defect cannot be changed by another independent segment. The k vectors are independent and every nonzero vector in their span is therefore a bad discrepancy.

Any bank of fewer than k linear reports has a nontrivial kernel on this k-dimensional space. This produces a genuine simultaneous splice undetected by the entire XOR bank. Merely observing that each individual defect intersects an address would not give this linear lower bound; closure under all simultaneous splices is what makes it hold.

## Applying the four verified splice intervals

Use the four exact alternatives in the linked replay; their disjoint discrepancy intervals and hot depths are:
```
486–508    hot at 79, respects eight rows
4259–4288  hot at 80, respects nine rows
4434–4490  hot at 80, respects nine rows
153–213    hot at 75, respects nine rows
```
The two middle intervals force two reports at row 80. Add the first interval to get the eight-row lower bound three at 76–79, or add the early interval to the middle two to get the nine-row lower bound three at 74–75. All four force the eight-row lower bound four at 74–75. Upper bounds are the original raw-bit banks, which are valid linear reports.

The source's stronger eight-row **raw** lower bound of five does not by itself establish a fifth XOR. It proves that no *single coordinate* handles the early class. A linear functional might handle it. More precisely the three late intervals generate a space L of independent bad changes; on the early region, quotient the reported syndrome by the image of L. If the early bad discrepancy family has an odd XOR dependency, then no one-bit quotient syndrome separates it, and five reports follow. If one functional does separate the whole relevant early class, this particular lower-bound route cannot establish five.

The finite input model still supplies genuine off-wall colors. This is neither a prime-gap theorem nor a result on the Rule 30 center.
