# An actual affine partial heptagon board, and why it must be edited

Use the [14-site heptagon split](README.md). This records a concrete construction obstruction, not merely a candidate size.

## Affine first fill

Each of the fourteen singleton pools has at least 49 boundary vertices. Mark 49 in each by \(K=\mathbb F_{49}\), assign fourteen distinct slopes \(a_i\in K\), and give each of 2,401 far vertices one marked singleton contact per pool:
\[
w_i(x,y)=a_i x+y,\quad (x,y)\in K^2.
\]
Every pair of slopes produces all ordered pairs of marked singleton addresses exactly once. Hence two of the new far vertices never share two contacts. Each new word covers every core site exactly once. The replay builds this board for \(r=0\), reserving 100 still-unwired far sites, with no edges inside the boundary or far layer. It verifies **34,391 edges**, all 14 core vertices at degree 57, and absence of triangles and squares by checking **2,162,412** oriented nonreturning wedges.

## Keeping the entire affine fill leaves too little room

For each rim site there are 52 singleton neighbors (49 marked and three unmarked) and one pendant-pair neighbor. Hence at that position there are exactly four possible non-affine contacts, regardless of \(r\). A new far vertex can take at most one marked singleton neighbor in the whole heptagon template if all old affine rows are retained; two would repeat a pair already supplied by an old row. It must cover all seven rim sites, so it needs at least six of the non-affine rim contacts. There are only \(\binom72\cdot4^2=336\) non-affine rim pairs across distinct positions, and each additional vertex needs at least 15 of them. This permits at most **22** additional words; a complete degree-57 candidate needs \(100-r\ge97\).

Even allowing edits, suppose \(e\) original affine rows are not retained and there are \(100-r+e\) new rows, whose remaining contacts may be arbitrary under the same heptagon template. If a new row uses \(t\) marked rim contacts, it uses \(7-t\) unmarked or pendant rim contacts. Deleted rows free at most \(21e\) marked rim pairs altogether, while the non-affine budget is still 336. Since, for each \(t=0,\dots,7\),
\[
\binom{t}{2}+2\binom{7-t}{2}\ge12 ,
\]
we obtain
\[
12(100-r+e)\le 21e+672,\qquad
e\ge\left\lceil(528-12r)/9\right\rceil.
\]
Thus at least **59, 58, 56 or 55** old affine rows must change, for \(r=0,1,2,3\). This already holds before requiring any final \(B\) or \(C\) adjacency. It rules out preserving the full affine fill, not using a different address design or abandoning the fixed marked pools.

## A parallel pentagon repair test

The [earlier pentagon array](../moore_mobius_prime_packets_20261124/PENTAGON.md) gives 55 slots per column and 2,970 far words. Its missing pairs are the direct and two-step pentagram matchings. The explicit 55-sheet monodromy \(\pi\) is trivial exactly when one can append the missing 55 rows without changing any original row.

If \(\pi\) moves \(s\) sheets, completing the array by changing rows requires deleting at least \(\lceil3s/7\rceil\) original rows. On moved slots the uncovered-pair graph is a disjoint union of squares of the cycles of lengths \(5\ell\), \(\ell\ge2\). A newly added row with \(t\) moved entries can contribute at most \(7t/5\) old uncovered pairs: for \(t\le4\), use that a cycle square of length at least ten has no \(K_4\); for \(t=5\), either the induced maximum degree is at most three, or a degree-four vertex has four neighbors inducing exactly three edges, so at most seven edges occur. If \(e\) old rows are removed, each of five columns has at most \(s+e\) moved entries to refill. There are \(10s\) old missing moved pairs to fill, giving \(10s\le7(s+e)\). This is a necessary array patch budget, not a graph lifting test. In the smaller Hoffman–Singleton graph the pentagon monodromy is trivial, so the bound vanishes there.

The two repair bounds detect different failures: the pentagon bound measures twisting of the slot matchings; the heptagon bound detects the loss of room when using almost all available rim symbols in a large affine design.

Run **node patch.js** for the explicit partial graph and arithmetic checks.
