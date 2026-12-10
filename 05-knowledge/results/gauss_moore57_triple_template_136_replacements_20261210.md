# No two cheap Moore branches can touch: 136 triple-template replacements

This sharpens the [126-replacement argument](gauss_moore57_triple_template_126_replacements_20261210.md). The earlier proof excluded a broken path on three cheap branches. In fact the far endpoint need not be cheap at all. This forces the eight-symbol triple template to differ from a hypothetical degree-57 Moore bank by at least **136 individual matching-edge replacements**.

Use the same notation. For s≤55 the full signed support bound already gives at least 150 replacements. Thus s=56, and the only untouched branch is the reference branch, with identity transports. Write R for the total replacement cost, M_j for the sum of incident costs at branch j, and K=BΠ−ΠB. A cheap branch has M_j=4: it has two broken transposition tables reusing one exact unordered slot pair. This is because its two commutator blocks sum to zero at the reference, so share kernels, and the two projected lines uniquely determine a pair. Cost five is impossible by the rank-two versus rank-four argument in the earlier note. All other branches cost at least six.

## The third endpoint can have arbitrary degree

Suppose two cheap branches i and j are adjacent in the broken-table graph. Let k be j's other broken neighbor. The j−k discrepancy is a transposition because j is cheap, so its input from k is a single two-line plane U_(k,j) for a literal pair at k, regardless of the other tables at k. Let U_i be the pair plane of the cheap branch i.

The cancellation of the two blocks in column j at the reference gives identical unordered pairs at i and at the k endpoint of j−k: apply the column to an input which produces the literal source unit difference under its transposition commutator, then transport through the comparison permutations. Hence the two-step i−j−k acts on this same two-slot set by a swap, since the reference route already acts as identity.

Now choose any centered x at i orthogonal to U_i. Since i is cheap, Kx=0; the anticommutator forces KBx=0. Reading row j, with its only two broken neighbors i and k, gives K_jk P_ki x=0, because the diagonal block (Bx)_i is zero. Therefore the direct permutation P_ki maps U_i into U_(k,j). It sends the literal pair difference to a vector supported on just two slots. The only two-slot line in that target plane is its literal pair line: a general vector is
    b h+(a−b)Πh,
and if a≠b then at least 28 coordinates off the two slots survive, by minimum support 30 of W. Thus the direct table also transports this same pair, and must swap it to avoid the reference identity. It repeats the route i−j−k. This contradiction proves that cheap branches form an independent set.

## Degree accounting and the last 135-edit case

Let there be h noncheap branches. Both broken neighbors of every cheap branch are noncheap. The total noncheap degree is at most Σ_(noncheap j)(M_j−3)=2R−224+h. Thus
    2(56−h) ≤ 2R−224+h,      h ≤ R−112.
Consequently R≥135.

If R=135, these bounds give h=22 or 23. For h=22, the 22 noncheap branches have 134 incident cost units in total, so their total broken degree is at most 67. But the 34 cheap branches need 68 incidences. Hence h=23. Now all noncheap branches cost exactly six. Each has degree two or three; let x be the number with degree two. There are exactly 66 cheap-to-noncheap edges, so the number of noncheap-to-noncheap half-edges is (69−x)−66=3−x.

At a degree-two noncheap branch the two incident costs must be equal. Indeed for a generic reader input in that branch the two unprojected discrepancy vectors have full moved support: every pair of distinct triple indicators gives a nonzero reader functional, and there are only finitely many to avoid. Reference cancellation says their sum lies in W; it has support at most six, so it vanishes. The two moved supports are identical and both costs are three. A degree-three cost-six branch, or any cheap branch, only uses cost-two tables. Thus each degree-two noncheap branch must have two degree-two noncheap neighbors. In particular 2x≤3−x, and 3−x is even, so x=1. A single such branch cannot have two distinct neighbors of the same kind, contradiction. This excludes 135 and proves 136.

No claim is made that 136 is sharp or that a Boolean Moore-57 graph exists.
