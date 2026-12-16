# A second 73-line Moore trade proof by pairing static witnesses

This strengthens the [changed-core ball bound](https://github.com/eliottcassidy2000/math/blob/6f0191f21d14b231faf0eb44d9cc2cc6c51c8432/research/moore57-grid-trades-seventy-lines-via-changed-core.md) and independently reaches the [minimum-gain reciprocity frontier](https://github.com/eliottcassidy2000/math/blob/e6d12e2f2343e38c7002c0c5064ce362df6ef0de/research/gauss-moore57-trade-73-lines-minimum-gain-reciprocity.md). All statements concern two hypothetical completions on the same labeled grid.

Reuse R<=C affected lines, x=56-R, y=56-C, changed set W and common static rectangle U. Let q be the least possible gain permitted by the [pointwise witness inequality](https://github.com/eliottcassidy2000/math/blob/45bae9aa8b73c12f36a19f2a11ed07ddae077ab3/research/ramanujan_moore57_grid_trade_static_rectangle_bound.md), and l=max(0,x+y+q-55,x+y+3-R). Each changed cell has at least l direct neighbors in U, and the changed induced graph has at least q²+1 vertices. Charge an unordered pair of static neighbors to its changed middle cell. No pair can be charged twice (girth at least five); no charged pair can inhabit a common static row or column, since it already has a boundary common neighbor. Hence
`|W| l(l-1) <= xy(x-1)(y-1).`
This uses pairs of static neighbors, rather than checking only how many sites each changed vertex reserves.

There is an additional exact inequality: each vertex of U sees R+C-55 plus its degree inside U vertices in the affected rectangle, by inclusion-exclusion on its row and column neighbors. If e_U denotes internal edges in U, then `|W|l <= xy(R+C-55)+2e_U`. Also those e_U adjacent pairs in U cannot be charged, by triangle-freeness. Combining gives
`|W|l² <= xy[(x-1)(y-1)+R+C-55].`
These tests remain valid when no changed vertex exists in some cell of the affected rectangle and do not assume regular trade degree.

Exact replay: for R=30,...,37 and C=R,...,56 collect integers s with max(x,y)+2<=s<R satisfying
`s*max(0,x+y+2-s)+max(0,x+y+s-55,x+y+3-R)<=xy`.
If empty, reject. Otherwise use q=min(s) and l as above; reject if either paired bound fails with |W| replaced by q²+1, or if (q²+1)l>Rxy. The first C not excluded for successive R=30,...,37 is
`56,49,45,42,40,38,37,37`.
Thus R+C>=73, with equality profiles only (35,38) and (36,37), up to transpose. For larger R the inequality on the sum is automatic. Neither profile is claimed realizable. This is a separate pair-count proof, not a new nonexistence result.
