# A retirement budget for high-codegree insertions

Start from the [endpoint witness matching criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/8f67dd8bece7f002e9d069509260218f5bb05a0e/abstract-concepts/book-graft-matching-prism-and-two-page-increment.md), the [exterior shield](https://github.com/eliottcassidy2000/math/commit/a951b38c9f80fa03567cbebf0c78e5274efdde32), and the [cleared twin-root panels](https://github.com/eliottcassidy2000/each-problem/commit/5de1c70eca4f86bb848b0793ec07c7e4f2a7e193). Large codegree is not just an obstacle to one chosen insertion: it forces a quantitative minimum load on **the insertion graph itself**.

## Exact edge-wise charge

Let G be the old graph, I any set of original nonedges to add, D any old edges to delete, and c_G(uv) the old common-neighbor count of a candidate. For a final book cap b, every legal repair satisfies
[
\sum_{uv\in I}(c_G(uv)-b)_+
\ \le\ \sum_{xy\in D} \bigl(|N_I(x)\cap N_G(y)|+|N_I(y)\cap N_G(x)|\bigr)
\ \le\ 2\Delta(I)|D|.
]
Indeed for each candidate one must destroy at least c_G(uv)−b of its original wedge witnesses: triangles added elsewhere cannot remove any. Destroying a witness uses at least one deleted old wedge edge. An old edge xy can be used only for the two forms counted on the right. Double-deleted wedges only make the capacity bound weaker. No lower-page or regularity hypothesis is needed, so the obstruction holds even before checking that surviving edges remain covered.

In particular, if a matching of proposed insertions all have old codegree at least four, **no cap-two repair using only those insertions can have positive net gain**, even if arbitrary external old edges may be deleted. More generally, with all candidate codegrees at least L>2, an improving cap-two repair must have Δ(I)>(L−2)/2. Thus matching-based high-codegree witnesses can certify where to look, but cannot themselves be the insertion graph once their old codegree grows.

For a matching of candidates of codegree at least three, write D_j for the deleted edges whose capacity in the displayed formula is j∈{0,1,2}. Then net gain is at most
`|D_2|−|D_0|−Σ_(e∈I)(c_G(e)−3)`.
A positive gain needs a deleted old edge whose wedge retirement counts at *both* endpoints. Clearing outside edges incident to only one inserted endpoint cannot generate that saving.

## Sharp test on the named diagonal of a cleared panel

In the twin-root notation (u,v,w_i,a_i,b_i), the insertion a_i b_i has exactly one internal witness w_i. To see this, the two roots cannot witness it, each w sees only its own pair of leaves, and the A and B sides are independent. Unspecified off-diagonal A–B edges change none of these facts.

If every such diagonal has at most one exterior common neighbor, one may add **all** of them with no deletions. The diagonals form a matching, and no old witness belongs to the candidate endpoints. Therefore different diagonals cannot use the same old wedge edge, even if many diagonals share the very same exterior witness vertex. Each new edge gets one or two pages and every old edge gets at most one extra.

Conversely, if every proposed diagonal has at least two exterior witnesses, then **no deletion-and-insertion repair restricted to these diagonals can improve**. Each proposed edge has old codegree at least three, and each deleted edge has retirement capacity at most one relative to this menu. For a root, witness or exterior vertex this follows because it is not an endpoint of the proposed matching. For an old edge whose two endpoints are candidate endpoints, the only possibility is an off-diagonal A–B edge. It destroys no counted wedge for either candidate, since doing so would require an adjacency inside A or B to the other endpoint of a diagonal. Thus |D|≥|I|. This remains true for a subset of the diagonals and for arbitrary old-edge deletions.

The endpoint-cover reduction in bounded-gap Erdős #600 hosts makes the latter case the relevant one for clean panels. A profitable move must leave this diagonal menu, use higher insertion degree relative to the old witnesses, or mix in low-codegree candidates. No unrestricted gap follows.
