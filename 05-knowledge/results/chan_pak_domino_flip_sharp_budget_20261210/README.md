# An exact arc-flip budget: every monotone +2 is the small triangle move

A tournament seam must distinguish a numerical gain from retaining the old paths. Here is an all-order statement that gives an exact obstruction to retaining paths, and a separate all-height constructor when the aim is to prescribe the **gain** rather than the absolute count.

Let T orient u→v, T' reverse that arc and no other, F be the number of Hamilton paths using u→v in T, and R the number using v→u in T'. Put H_0=h(T−{u,v}), with the empty path counted once. Then

    h(T')−h(T)=R−F,             F+R ≥ 2H_0.

Thus no arc reversal is invisible to the Hamilton-path *set*, even if the count is unchanged. If the count increases by two, it discards at least H_0−1 old paths. In particular a monotone +2 flip (all old paths kept, equivalently F=0) is possible **only** in the 1→3 move: a single triangle is created in a transitive order, with optional transitive prefix and suffix. On the other hand, if the pair deletion is a transitive spine of m≥1 vertices, **every positive even gain from 2 through 2^m is attained by a monotone flip**. The latter assertion selects the gain, not the starting count.

## Two channels on one spine path

Take any Hamilton path x_1,…,x_m of the pair deletion. Put a_i=1 if x_i→u, b_i=1 if v→x_i. Use virtual states (a_0,b_0)=(1,0) and (a_(m+1),b_(m+1))=(0,1). In gap i the forward insertion indicator is a_i b_(i+1); the reverse is (1−b_i)(1−a_(i+1)). These formulas include both end gaps. Set d_i=a_i−b_i. The sum of the two indicators, minus d_i−d_(i+1), is entrywise nonnegative. With state order 00,01,10,11 its matrix is

    1 0 1 0
    1 0 2 1
    0 0 0 0
    0 0 1 1

Telescoping gives at least d_0−d_(m+1)=2 insertions. Every insertion yields a distinct path for a fixed orientation, and removing the adjacent pair recovers the base path, so paths from different base paths are distinct. There can be additional paths: their removal leaves two separate runs with an invalid join. The inequality deliberately does not discard the difference between an insertion and one of those additional paths.

## Sharp classification of monotone +2

If F=0,R=2, then H_0=1. The pair deletion is transitive: a directed triangle has three Hamilton orders and each extends one vertex at a time to distinct Hamilton paths of any larger tournament containing it. A tournament without a directed triangle is transitive. The case m=0 has no count change.

On the unique transitive spine, each gap must have zero excess in the matrix, and no gap may allow forward insertion. Starting from virtual 10 and ending at virtual 01, the resulting allowed language of actual spine states is

    (10)* 00 (11 00)* (01)* .

Indeed 10 can go only to 10 or 00; 00 goes to 01 or 11; 11 goes only to 00; and 01 stays at 01. The 10 prefix beats both marked vertices and the 01 suffix loses to both. Since the spine is transitive, these can be stripped as neutral ordinal blocks. In the remaining core the spine alternates the types 00 and 11, starting and ending with 00.

If that core has at least three spine vertices, say y_1,…,y_j, there is an additional reverse path

    y_2 → ⋯ → y_j → v → u → y_1.

The last and first spine types are both 00, so the displayed contacts hold. Removing the two apexes leaves the bad join y_j→y_1. This path is not among the two insertion paths, contradicting R=2. Thus the core has just one spine vertex, with u→y_1→v. It is transitive before the flip and a directed triangle after. This proves the classification including the old absolute count 1.

## Independent binary selection of an even gain

Fix a transitive m-spine. Make u beat every spine vertex, u→v, and x_1→v. For i≥2 choose b_i freely, with b_i=1 meaning v→x_i. Then a_i=0 for all i and b_1=0. Before reversal, u is the global source and no path can start with u,v: v loses to x_1, and the remaining spine has only its increasing Hamilton order. Hence F=0.

After reversal, a path using v,u is determined by choosing the subset of spine vertices to precede that adjacent pair. The chosen and unchosen subsets each run in increasing order. The empty preceding subset works (u beats all vertices); a nonempty subset works exactly when its maximum index i satisfies b_i=0. There are 2^(i−1) subsets of maximum i. Therefore the literal gain is

    R = 1 + Σ_(b_i=0) 2^(i−1)
      = 2 + Σ_(i=2)^m (1−b_i)2^(i−1).

These independent bits select precisely all even gains up to 2^m; no flip with transitive m-vertex deletion can gain more, since each of the 2^m subsets yields at most one path using the new arc. The starting count is the one-apex count of v against the spine, so it is not independently specified. This is a sharp signed repair theorem, not a proof of absolute Chan–Pak selection.
