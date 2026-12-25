# Remove sqrt(log n) from the adaptive parity certificate error

The [sharp leading n²/4 parity tariff](https://github.com/eliottcassidy2000/math/commit/db5661dcea82cb5e2d11f7bfa17cf33eec5ab06d) improves to n²/4−O(n^(3/2)) on an actual near-balanced score fiber in **every** order. The proof avoids both the exponentially many ordered partitions union bound and conditioning on the small probability of exact regularity.

## 1. A random tournament has uniform small cut imbalance

For disjoint sets A,B, let S(A,B)=#(A→B)−#(B→A). In a fair random tournament this is a sum of |A||B| independent signs, where |A||B|≤r²/4 for r=|A|+|B|. Hoeffding gives
```
Pr[|S(A,B)|>r^(3/2) sqrt(ln(2en/r))]
 ≤2 exp(-2r ln(2en/r)).
```
There are at most binom(n,r)2^r≤(2en/r)^r ordered such pairs with union size r. Summing over r≥2, failure probability is at most 2Σ_(r≥2)(2e)^(-r)<1/10. Empty shores have zero discrepancy.

For any linear ordering, recursively bisect its consecutive positions into two nearly equal consecutive blocks. The full signed forward imbalance is the sum of S(A,B) over all recursive cuts (each unordered pair crosses its unique least common ancestor cut). At depth ℓ each block size r≤ceil(n/2^ℓ)≤2n/2^ℓ, and block sizes sum to at most n. Since r ln(2en/r) is increasing up to 2n, the combined absolute cut bound at depth ℓ is ≤
```
sqrt(2) n^(3/2) · 2^(-ℓ/2) sqrt(1+ℓ ln2).
```
The infinite sum over ℓ converges. Thus the same one cut-good tournament has absolute signed forward imbalance O(n^(3/2)) under **all** orderings, with an absolute constant. This recovers all ordered partitions at once rather than union-bounding n^n orderings.

## 2. Repair degrees by few actual arc reversals

For odd n put k=(n−1)/2. The expectation of D=Σ_i |d_i−k| is at most n sqrt(n−1)/2 by the coordinate variance and Cauchy–Schwarz. By Markov, D≤2 n^(3/2) with probability at least 3/4. Hence there exists a tournament with both this degree bound and all cut bounds above.

If d_u>k>d_v, there is a directed path from u to v of length at most two. Otherwise v dominates u and every outneighbor of u (no path u→w→v), so d_v≥d_u+1, a contradiction. Reverse the path, decreasing d_u by one, increasing d_v by one, and leaving the intermediate score unchanged. This decreases D by two. Iterating gives an exactly regular tournament in at most D/2 path reversals and at most D physical arc reversals (counting repetitions). Each reversed arc changes any fixed ordering's signed imbalance by at most two, so the repaired tournament still has uniformly O(n^(3/2)) ordering imbalance. This is a constructive *existence* argument; it does not assume a random regular tournament satisfies the original independent-tail estimates.

For even n take the regular construction on n+1 vertices and delete one chosen vertex. Scores become near-regular. Any ordering of the remainder extends by putting the deleted vertex first or last so its signed contribution is nonnegative. Reversing the entire order handles the negative sign. Thus the same O(n^(3/2)) uniform ordering imbalance holds on the even board.

## 3. Convert to an actual parity certificate

If an unread directed graph has no odd directed cycle, its SCCs are bipartite and can be topologically ordered, as proved in the [previous note](https://github.com/eliottcassidy2000/math/commit/db5661dcea82cb5e2d11f7bfa17cf33eec5ab06d). For any ordered partition into its SCCs, choose internal linear orders with nonnegative signed forward imbalance (an order or its reversal does this). Concatenate. Its total signed imbalance is at least the cross-part signed imbalance, so all forward cross-part arcs number at most C/2+O(n^(3/2)), with C the number of cross-part pairs. The unread internal arcs number at most Σ|S_i|²/4. Combining and using C=(n²−Σ|S_i|²)/2 yields |U|≤n²/4+O(n^(3/2)).

Therefore every certificate on the repaired board's named score fiber must read at least M−n²/4−O(n^(3/2)) = n²/4−O(n^(3/2)). The fixed-bank balanced cut is an upper bound n²/4+O(n), so the leading coefficient is exactly 1/4 for adaptive worst case and even for the maximum hindsight certificate cost.

This sharpens the [affine-line lower density](https://github.com/eliottcassidy2000/math/commit/39d5dbffdd8a3306542e0274f08247ccac9a8a3a) using a hierarchical named cut decomposition, not independent triangle approximations. The score repair is an actual directed path reversal, preserving all other named scores at each step. It is a finite structural analogue of the archive's [recorded circulation debt](https://github.com/eliottcassidy2000/each-problem/commit/a663be2f62dcf0cc369aaa751a631480a4604178) and [hierarchical physical prefix cells](https://github.com/eliottcassidy2000/math/commit/7d1231baeae0eba5ce0768209ce51e58ef5570c0). Exact finite equality beyond seven is still open; none of this is a Hamilton-count claim.
