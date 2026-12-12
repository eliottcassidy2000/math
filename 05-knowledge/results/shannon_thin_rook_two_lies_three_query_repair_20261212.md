# Two lies on two rows: exactly three extra reads for a fixed cubic first bank

For a binary \(2\times n\) cross-cut, \(n\ge5\), a legal query reads the XOR of two cells in the same row or column. Recover the rectangle modulo global complement against two incorrect replies. The unrestricted adaptive cost is between \(3n\) and \(3n+3\), and the latter is **exact for the two-stage protocol below**, where the first \(3n\) reads are fixed. This sharpens the constant in Hadamard's twisted-row thin-board construction for two lies. It does not give an additive lower bound for unrestricted adaptive protocols.

## A triangle-free, quadrangle-free cubic probe bank with rigid small cuts

Query every vertical edge. In the first row query the cycle of step one on the column labels modulo n. In the second row:

* If n is odd, query the cycle of step two.
* If n is even, the step-two edges form disjoint even-label and odd-label cycles. Remove \((0,2),(3,5)\), and insert \((0,3),(2,5)\), joining them into one cycle.

The two row cycles have no column pair in common. The entire cubic graph has no triangles or four-cycles: a four-cycle using vertical edges would require the same column pair in both rows, and a horizontal four-cycle would require a four-vertex row.

Every cut of size at most four isolates either a cell or two adjacent cells, up to global complement. To prove it, note that splitting either row costs at least two horizontal crossings.

* With no split row, a proper cut uses all n vertical edges.
* With one split row there can be at most two vertical crossings, leaving at most two exceptional cells after complementing if needed. A nonadjacent pair would cost six by cubicity.
* With both rows split there can be no vertical crossings. The same column set must be an interval in both row cycles. An interval of the step-one cycle with at least two columns on each side has exactly four step-two crossings before the splice. In the even case replacing the two removed edges cannot decrease this count: the parity of the local count is preserved, and a decrease would require both removed edges to cross and neither added edge to cross. Membership on \(0,2,3,5\), in their cyclic order, would then alternate, impossible on an interval. So a common proper interval isolates only one column or its complement, giving a vertical adjacent pair.

## Repair depends on how many lies each candidate has already used

After the cubic bank, choose a codeword \(y\) with minimum discrepancy s from the reports. The promised true input gives \(s\le2\), and ordinary integration along a spanning tree tests each of the at most quadratic many candidate corrections of size up to two. Any rival is a cut of size at most four relative to y, by the triangle inequality. A cut of size \(k\) crossing \(j\) of y's mismatching edges makes the rival's discrepancy \(s+k-2j\).

* **\(s=0\):** no rival because the cut distance is three.
* **\(s=1\):** the alternatives are y and precisely its two single-cell flips at the endpoints of the mismatching edge. Each flip already spends two lies; only y may still lie once. Ask one legal comparison sensitive only to the first endpoint flip and one sensitive only to the second (compare each endpoint to a third cell in its row). Relative to y, the two replies are either \(00\) (y), or one coordinate is 1. In the latter case repeat that comparison once. The rival must remain truthful, while y must have spent its final lie producing the 1, so the repeat distinguishes them. At most three extra queries.
* **\(s=2\):** no more lies are possible, and every rival must cross both mismatching edges. A singleton rival would have discrepancy one, contradicting minimality, so a rival has to be an adjacent pair. If the two mismatch edges meet, the pair must consist of their common endpoint and its third neighbor; the other two endpoints cannot form a pair because there is no triangle. If the mismatch edges are disjoint, an adjacent pair joins one endpoint of each. Two such cross adjacencies would create a triangle (if sharing an endpoint) or a four-cycle (if disjoint). Thus there is at most one rival. Repeating either mismatch distinguishes it in one query.

**Exactness after this bank.** Take a transcript with exactly one discrepancy from y. There are three viable hypotheses as above. In any binary adaptive two-query continuation (padding stopped branches if needed), y alone can generate three distinct transcripts, because it has one available lie; the rivals can each generate one. Five distinct transcripts cannot fit into four. Thus the worst-case overhead after this fixed first bank is exactly three. The unrestricted \(3n\) lower bound is the truthful-branch singleton degree argument: every cell must be involved at least three times, or flipping it would reproduce the transcript with at most two lies.

Literal controls: 698,874 nontrivial cuts on widths 5 through 10; 4,585 first-bank error patterns on widths 5 through 14, setting the true matrix to zero by XOR symmetry. The maximum candidate counts at s=0,1,2 were respectively 1,3,2. The global complement remains unobservable.
