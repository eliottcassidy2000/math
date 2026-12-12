# Two lies on two rows: the exact adaptive budget is 3n+3

For a binary \(2\times n\) cross-cut, \(n\ge5\), a legal query reads the XOR of two cells in the same row or column. Recover the rectangle modulo global complement against two incorrect replies. The unrestricted adaptive cost is **exactly \(3n+3\)**. This sharpens the constant in Hadamard's twisted-row thin-board construction. The lower bound below also applies to the [Euclid upper bound](https://github.com/eliottcassidy2000/math/commit/01a0a66f2f901bc585e41a56e178519cdcb7ee87) on rectangles with an even side at least four and the other at least six, making it exact there.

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

**Exactness after this bank.** Take a transcript with exactly one discrepancy from y. There are three viable hypotheses as above. In any binary adaptive two-query continuation (padding stopped branches if needed), y alone can generate three distinct transcripts, because it has one available lie; the rivals can each generate one. Five distinct transcripts cannot fit into four. Thus the worst-case overhead after this fixed first bank is exactly three. 

Literal controls: 698,874 nontrivial cuts on widths 5 through 10; 4,585 first-bank error patterns on widths 5 through 14, setting the true matrix to zero by XOR symmetry. The maximum candidate counts at s=0,1,2 were respectively 1,3,2. The global complement remains unobservable.

## Rolling the truthful degree bound back: an unrestricted additive lower bound

In fact, for any fixed lie allowance \(e\ge1\) and any pair-XOR comparison graph on \(N\ge3\) cells with \(L=(e+1)N/2\) integral, the unrestricted adaptive budget is at least \(L+e+1\). This strengthens Euclid's last-reply lower bound by applying it to prefixes, not just terminal transcripts.

Assume the budget is \(L+e\) and follow a completely truthful execution. Its terminal query graph has minimum degree \(e+1\): otherwise a singleton flip can imitate every reply with at most e lies. Hence the path has length at least L. Consider its last query, and then roll back along the truthful path through each step \(j>L\). If either endpoint of query j has degree at most \(e+1\) **in the prefix through that query**, flip the j-th reply. The original matrix then has \(e-1\) lies left. The matrix flipping only that endpoint can reproduce the preceding transcript and the inverted j-th reply with at most e lies (one fewer than its prefix degree). It may now answer truthfully, and the original matrix could imitate that continuation because the budget leaves at most \(e-1\) future queries. This contradicts correct recovery. Thus those endpoints have degree at least \(e+2\) before rolling back each edge. Removing it preserves minimum degree \(e+1\). Inductively the prefix of length L is \((e+1)\)-regular.

Now invert reply L instead. The true matrix has \(e-1\) lies left, and the two singleton flips at the last edge's endpoints are viable with exactly e previous lies each. They are three distinct matrices modulo a global flip since \(N\ge3\). There are at most e remaining queries. After padding the continuation to depth e, the first matrix alone can produce \(2^e-1\) distinct answer strings, one for each pattern of up to \(e-1\) future lies; the other two each need one disjoint string. There are only \(2^e\) strings. This contradiction proves the lower bound. For \(e=2\) and even N it is \(3N/2+3\), matching the thin construction and Euclid's taller rectangles.
