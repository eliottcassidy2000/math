# Sharp third-fold width for a \(p^k\) Smith factor

The [third-fold interval forest](https://github.com/eliottcassidy2000/math/blob/5d75c1a6ca27732a0503c4a60ea68414148c56c1/research/gilbreath-third-fold-smith-forest-sharp-prime-width.md) gives width \(2p+3\) for the first hidden \(p\). Higher powers are cheaper than a tent of height \(p^k\). The minimum number \(m\) of half-gaps in a positive strict-sign-and-tie chamber through fold three, for any Smith factor divisible by \(p^k\), is
\[
 m_{\min}(p,k)=
 \begin{cases}
 2k(p+1)+1,&p\text{ odd},\\
 7,&p=2,\ k=1,\\
 5k+1,&p=2,\ k\ge2.
 \end{cases}
\]
The constructions have precisely one nonunit invariant factor, \(p^k\).

## Two disjoint augmenting paths give the lower bound

Use the interval forest after the unit eliminations in the linked proof. Every nonzero row has degree at least two: the weighted row annihilates a strictly positive column assignment. All rows are matched at full rank by Hall, as in the forest proof. Let \(r\) be the row count and \(M\) a minimum \(p\)-valuation matching of size \(r-1\). A matching of size \(r\) has valuation at least \(v_p(M)+k\) since their minimum cost difference is the last Smith exponent.

From the unmatched row, follow either of two distinct incident edges. At every matched column, cross its unique matched edge to the next row and then take an unmatched edge out; degree at least two provides one. A forest gives no repetition, so both routes end at unmatched columns and are disjoint outside their root. Each is an augmenting path and therefore has net valuation at least \(k\) (added edges minus removed edges). Thus the valuations on its forward edges alone sum to at least \(k\).

If its forward edge valuations are \(e_i\ge0\), their overlaps use at least \(\sum_i p^{e_i}\) second-fold slots: a coefficient of absolute value \(c\) needs at least \(c\) signed slots. The reverse matched edges require at least one slot each. With \(d\) forward edges there are \(d-1\) reverse edges. So each arm consumes at least \(F_p(k)-1\), where
\[
 F_p(k)=\min_{\substack{e_i\ge1\\ \sum e_i=k}}\sum_i(p^{e_i}+1).
\]
The minimum with valuations summing to at least \(k\) gives the same result: discard zero valuations and reduce the sum down to \(k\), which only lowers the cost unless it was already minimal. Overlap slots are disjoint between edges. The two paths therefore use at least \(2F_p(k)-2\) slots among the \(m-2\) available. This yields \(m\ge2F_p(k)\).

For odd \(p\), the unique optimal partition has \(k\) ones, so \(F_p(k)=k(p+1)\). At \(p=2\), optimal partitions use only twos, and one one when \(k\) is odd. To verify: \(2^2+1<2(2+1)\), while \(2^e+1\) exceeds the cost of splitting into twos and at most one one for every \(e\ge3\). This gives \(F_2(k)=5\lfloor k/2\rfloor+3(k\bmod2)\).

**The one-slot equality obstruction.** At \(m=2F_p(k)\) every slot is accounted for by those two paths. In particular, the root row has just its two forward edges, with magnitudes exactly the respective \(p\)-powers. For odd \(p\), and also for \(p=2\) with \(k\) even or \(k=1\), these powers are equal because all optimal parts are equal. The root row then forces its two column magnitudes equal. They are adjacent in the root interval when there is no spare slot, so in the exact chamber they instead form one column. This contradicts their being two forest edges. Thus those cases require one extra slot.

## Realizing the lower bound

Make a path of rows and columns, with a central row and two arms read outward. Choose an optimal ordered partition of \(k\) on each arm. The first part is the valuation of the root edge on that side; each later part is the valuation of an outward edge of an arm row. Each nonroot row has its inward edge of magnitude one. Along the path, give each row a positive coefficient on the left and a negative one on the right. Assign each arm's outermost magnitude one and work inward by multiplying by the outward edge powers. At the root the two weighted contributions are both \(p^k\), so all rows vanish on this positive assignment.

Realize the row weights as steps of the given second-fold magnitudes: each row starts at first-fold value zero, rises during its left overlap, and falls during its right overlap back to zero. Subdivide by the indicated edge magnitudes. Across row boundaries the shared column's magnitudes agree and are contracted by third-fold ties. Adjacent columns have different magnitudes except across the central seam if its two powers are equal; in that case insert exactly one zero-magnitude plateau step in that row. At \(p=2\) and odd \(k\ge3\), start one arm with its part one and the other with a part two, so the seam has no plateau. Integrate the nonnegative first-fold values from a positive half-gap to get the claimed chamber.

The nonroot unit edges form a matching of size \(r-1\). When the root is matched on one side, every remaining row on that side must take its outward edge, paying total valuation \(k\); the other side can take all its unit edges. Hence the full minors have gcd \(p^k\) and the previous determinantal divisor is one. The [replay](gilbreath-third-fold-prime-power-width-replay.js) constructs 105 integral witnesses and checks these minors. For \(p=2\), widths for exponents \(1,\ldots,5\) are \(7,11,16,21,26\). An exponent-three witness is
\[
(1,1,2,4,4,6,10,16,24,28,28,32,35,37,38,38).
\]
This is an exact chamber-width theorem, not an unconditional prime realization. It replaces exponential tent width by linear width by making the missing divisor accumulate along a marked path.
