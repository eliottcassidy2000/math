# Balanced carrier: exact cut spectra in EVERY ternary skew fiber

Extend the [balanced carrier skew quotient](https://github.com/eliottcassidy2000/math/blob/ec60b9481ee9e0fff95b7e079815ba0c46c62d2a/research/chan-pak-balanced-carrier-skew-ferrers-exact-pair-tower.md). At X=2^k u+d, u=4Y+2, the C3 carrier is
    H=H0+3uD+3p(d)+2b0,    D=d−rev_k(d).
The ternary skew word is uniquely determined by D. We now close its exact residual fibers.

Let r=floor(k/2). The paired positions i and k−1−i are free exactly when their skew digit is zero, and otherwise both bits are forced. Include the center position as a free single node when k is odd. Let F be the ordered set of free positions (outer to inner); each free paired node has common bit x_i.

## Exact residual cut polynomial
The digital surcharge p(d)=Σ_(i<j)(1−b_i)b_j W(j−i), W(1)=2, W(h)=2^(h−1) for h≥2. For two free paired nodes i<j, their four raw interactions combine to
    [x_i≠x_j] J_ij,   J_ij=W(j−i)+W(k−1−i−j).
If j is the unpaired center, J_ij=W(j−i). Interactions involving one forced asymmetric pair and one free node are independent of the free bit: complement-and-reverse preserves the forced skew and toggles the latter. Equivalently the two directional contributions cancel their linear field. Thus
    p(d)=p_fixed + Σ_(i<j in F) J_ij [x_i≠x_j].
This is a cut energy on a *named* free-node graph, not an aggregate count of symmetric tilings. Complementing all free bits preserves p.

## Monotone residual tower and its only tie
If F is nonempty, fix its outermost free bit to0 (quotient by simultaneous complement), and read the rest in lexicographic order, outer to inner. For even k, the cut value is strictly increasing. For odd k, it is weakly increasing and can tie only once: when F is an entire consecutive suffix ending at the center, with at least three nodes. In that case the tie is between the last two assignments.

Proof. A lexicographic increment changes some free node j from0 to1, with all later free bits from1 to0. Edges internal to this suffix keep their cut status, so the increment is
    Δ = Σ_(i<j in F) (1−2x_i)(J_ij−Σ_(l>j in F)J_il).
Write J_il=2^(−i−1) a_l + [l=i+1], where a_l=2^l+2^(k−1−l) for paired nodes, and a_l=2^l at the unpaired center. The bracket term contributes only [j=i+1], because all l>j>i. Put A=a_j−Σ_(l>j in F)a_l. If j is paired then even including the entire inner tail gives A≥3·2^j by the geometric series; if j is center then A=2^j exactly. The weighted earlier sum is at least 2^(−j), because the outermost free bit is0 and the negative contributions are bounded by the full geometric tail to j−1. Hence Δ≥A/2^j−1. This is ≥2 for a paired j and ≥0 for center j. Equality at a center requires all positions between the outermost free node and j to be free, all intervening earlier free bits1, and the adjacent predecessor of j to be a 1. This is exactly the indicated consecutive suffix of length≥3 and the final lexicographic increment. This proves the result without testing each of the exponentially many free subsets.

Consequences:
- If the outer pair of the low word is symmetric (skew digit zero), p equal under complement but b0 changes. Each distinct cut yields two genuine consecutive odd counts.
- If that pair is asymmetric, b0 is already fixed; each distinct cut gives one count and the paired raw addresses collide exactly.
- The only additional cut collision is the single center tie classified above. Thus a fiber with f=|F|>0 free bits has 2^(f−1) distinct cut values, minus 1 in the specified exceptional odd case. If f=0 the count is unique.

## Complete exact spectrum size at a separated height

Since 0≤p(d)≤d (induction on p recurrence, all values even), the residual surcharge 3p(d)+2b0 lies in [0,3·2^k−4] (p(d) is even). If u≥2^k, distinct D-blocks are separated by at least four counts (spacing at least3u). For such high addresses the number of distinct exact Hamilton-path values over all 2^k low words is therefore explicit:
- k=2r: 3·4^(r−1)+2^(r−1). Among them 4^(r−1) disjoint consecutive pairs come from outer-zero skew.
- k=2r+1, r≥2: 6·4^(r−1)−2^(r−1). For k=3 the count is6.

Proof of counts. Each paired ternary entry has two nonzero choices (one raw assignment each) and one zero choice (two raw assignments). At even k, fixing outer skew zero contributes 2·4^(r−1) distinct values. Fixing outer skew nonzero gives two choices and quotient by complement of the residual zero entries, except when there are no free entries; the sum is 4^(r−1)+2^(r−1). At odd k, the center is always free. Outer-zero skew contributes 4^r minus2 for the one full-suffix tie (r≥2). Outer-nonzero contributes 2·4^(r−1), minus one for each skew pattern whose free positions form a consecutive suffix of length≥3. Their count is Σ_(z=2)^(r−1)2^(r−z)=2^(r−1)−2. This yields the formula.

Thus about three quarters of the 2^k raw addresses give distinct exact counts, and a fixed high-address extension includes a large explicit bank of adjacent pairs. This is a stronger full-fiber result than the previous palindrome-only construction.

## Exact target inversion inside a separated carrier
For fixed Y,k,u above, a target H can occupy at most one D-block. The uniquely determined ternary skew then specifies F and the fixed bits. The residual cut values are ordered lexicographically after choosing the outer free bit, so binary search recovers a candidate assignment and checks H exactly; the single tie is handled explicitly. If outer skew is zero, the target's residue mod6 determines its complement choice. This is an exact compiler for the separated blocks, not yet a covering lemma over their integer gaps. When u is smaller, distinct skew blocks may overlap; exploiting—not discarding—those overlaps is the natural next route to complete coverage.

This realizes the ordinary-Aut tower analogy concretely: retain the canonical ternary quotient and the small free residual cut; no hidden scalar-only carry is silently forgotten.
