# Three erasures in sliding Gilbreath chords: exact budget

Extend [the two-erasure theorem](https://github.com/eliottcassidy2000/math/blob/c0e2dd5e05997aeae54a8d4377a4a3aa74291001/research/hadamard-gilbreath-sliding-chord-exact-two-adaptive-erasures.md). The named lag forest has c≥4 columns of size at least two, and s edges. A query is any XOR of two named raw prime-ending bits. Repeated physical queries are forbidden. The oracle announces up to three erasures. With feedback, the exact number of attempts in the worst case is
```
s+3   if all columns have at least five labels;
s+5   if at least three columns have exactly two labels;
s+4   otherwise.
```
This holds for recovering the lag XORs, recovering their ordinary-band differences, and even deciding joint silence.

## Lower bound

On the all-zero answer path each connected successful-query component may be independently complemented. For raw chords every lag column must be contained in a single component. For joint silence a component may cross either no lag edges or every lag edge. If one crosses every edge, every other nonempty component touches at least one lag edge and so also crosses all edges. Since an edge has two endpoints, this requires exactly two components. Hence with at most s+1 successful comparisons (leaving at least c−1≥3 components), a silence certificate also has to contain each entire lag column.

Three initial erasures give s+3. If a column has at most four labels, reserve erasures to suppress the comparisons from one fixed vertex to its internal mates; after s successes spend the unused erasures on the next attempts. With s successes and the vertex internally isolated, a certificate is impossible: connecting all lag columns at that rank would have required no cross comparisons. The lower bound is s+4. Precisely, before reaching the stated success threshold the marked comparisons are always erased; after reaching it, the remaining budget can be used on arbitrary queries, since the algorithm cannot yet terminate.

If at least three columns are pairs, reserve one erasure for each of their internal comparisons. With at most s+1 successes no certificate is possible while these edges are missing. In fact any successful component that contains some such pair must contain at least two entire lag columns: otherwise it has just the pair's two labels and no connecting edge. Grouping at least three marked pair columns into nonsingleton groups merges at least two columns, so their connection costs at least s+2 successes. As before, at s+1 successes exhaust unused erasures on the next attempts. This yields s+5, even when some of the reserved comparisons were never attempted.

## Upper bound

First greedily join distinct successful components in each column using unused internal comparisons until no such query remains. Every disconnected column has spent at least one erasure. A column split into three or more pieces has spent at least three erasures; consequently this can happen only in isolation. A column of size ≥5 cannot be disconnected with three erasures. If there are b broken columns, let d be their total loss of internal forest rank. Exactly s−d successful comparisons have been spent.

* One broken column: choose an intact host column. There are at most two unused erasures. If a host with at least three labels exists, each broken piece has at least three unused edges to the host, so attach each piece once, for d+1 successes. If every available host is a pair and two erasures remain, attach to one host until a piece's two available edges are both erased. That spends the remaining erasures; attach that piece through a second intact host and, if necessary, connect the two hosts. Any other pieces can be attached freely. This spends at most d+2 successes. This second case is relevant only when there are at least three pair columns: one erasure on the broken column means that it too was a pair. If fewer than two erasures remain, a pair host is sufficient.
* Two broken columns: each has two pieces. At most one erasure remains. The four piece-to-piece cross edges form a K_(2,2), connected after any one erasure, so three successful comparisons join both columns at cost d+1.
* Three broken columns: all three are pairs and no erasures remain. Join two of the pairs into one component with three cross comparisons. Join the third pair through one intact host, using two comparisons. Total five successes equal d+2, since d=3.

Always query across distinct successful components, so there are no redundant successes. Total attempts are successful comparisons plus at most three erasures. Connecting each column recovers the raw XORs and hence also the weaker outputs, closing the bounds above.

## Shifted thresholds on the Gilbreath band ladder

For ordinary width-h dyadic bands, K consecutive bands give s=h+K and n=2h+K active labels, in h nearly equal columns. For h≥4, at least three pairs remain iff 1≤K≤h−3, and every column has at least five labels iff K≥3h. Thus the exact budget has two plateaus across the thresholds: K=h−3 and h−2 both cost 2h+2, while K=3h−1 and 3h both cost 4h+3. At h=256 those repeated costs are 514 and 1027. This is the binary adaptive comparison model, not an estimate for entering integer height or actual prime randomness.
