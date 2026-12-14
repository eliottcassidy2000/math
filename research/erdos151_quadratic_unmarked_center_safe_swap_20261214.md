# A quadratic Erdős #151 swap budget at an unmarked maximum-degree center

The [15-edge order-40 swap theorem](https://github.com/eliottcassidy2000/math/commit/f52c9838d2730ca7e983b19c98c83562f0ca41c0) distinguishes the unmarked center from centers with isolated link vertices. Keeping this distinction and the degree parameter gives a quadratic improvement whenever **one** unmarked maximum-degree center is available. This is a safe-set theorem, not a one-site extension of the whole old neighborhood.

Let G have order n, maximum degree d, and let v have degree d. An edge is free if it lies in no triangle. A safe set contains no ambient maximal clique of size at least two. Put u=n−d−1, let t count the free edges incident at v, and let b count exterior vertices that have any free edge into N(v).

**Theorem (unmarked case).** If t=0, a safe (d+1)-set exists whenever
```
2b < 2[3u−d(d−1)] + (d mod 2).
```
At n=floor(d²/2), the bound is quadratic, asymptotic to d²/2. At (n,d)=(40,9) it permits **18** free edges, with no placement restriction beyond the existence of one unmarked degree-nine center. At (50,10) it permits **26**; at (5000,100), **4796**. One can replace b by the global free-edge count f to obtain these convenient sufficient bounds; the actual theorem only measures b at the chosen v. In a d-regular graph an unmarked center exists whenever 2f<n, so at order 40 the example covers 18 free edges automatically. Unrestricted [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151) remains open.

**An isolate trade for any t≥1.** A sufficient local condition for a safe swap at v is
```
2(t+2)u > (t+3)b + (t+1)[t²+(d−1)(d−t)].
```
For any fixed t and n=floor(d²/2), this allows about d²/(t+3) exposed outsiders. Since b≤f−t, it also gives a sufficient global free-edge budget given one center with t incident free edges.

## Proof, keeping the local counts separate

Set S=N(v), and remove its t link isolates to get the active set T, A=d−t. Let F=G[T], and put X=2e(F)−A, D=Σ_{a∈T}(d−deg(a)). An exceptional exterior vertex is one counted by b; let b₀ count those having no T neighbor. Every ordinary exterior site sees both ends of an edge of F, or it extends S safely. Let r be the total surplus of T contacts above two per ordinary and one per exceptional site outside the zero-T group. The capacity of T into U is (d−2)A−D−X, so
```
r+D+X ≤ (d−2)A−2u+b+b₀.
```
Let C count ordinary sites with exactly two T contacts, namely the endpoints of their edge class. Then C≥u−b−r. A class of t+2 such sites gives a swap: omit all isolates and one endpoint of the class edge, keep the rest of T, and add the t+2 sites. Old cliques extend by v; any clique of size at least two involving a newcomer extends by the omitted endpoint. So if no safe set exists, C≤(t+1)e(F).

For t≥1, assign each zero-T site to one free neighbor in the isolated set. Two sites assigned to the same isolate cannot be adjacent, since their incident edges there are free. A group of t+1 would itself be a safe addition to T, hence b₀≤t². Subtract (t+1)e(F) from the capacity lower bound for C. The coefficient of X is (1−t)/2, so substitute the upper bound on X from the same capacity ledger. This gives
```
C−(t+1)e(F)
≥ (t+2)u − (t+3)b/2 − (t+1)[b₀+(d−1)A]/2 + (t+1)D/2.
```
The asserted strict condition yields a contradiction.

When t=0, each edge gets at most one clean site. Call an exceptional site simple if it has a unique T parent; then its edge to that parent is free. Two simple sites at the same parent are independent and give a swap after omitting that parent. A simple site also gives a swap with a clean site on any edge incident to its parent: the two newcomers are nonadjacent because their adjacency would put the free parent edge in a triangle. Thus, writing s for the number of simple sites, one has s≤d and s≤2(e(F)−C)=d+X−2C. Nonclean ordinary sites and nonsimple exceptional sites spend separate surplus units. Therefore
```
s ≥ u−C−r ≥ 3u−d(d−2)−b+D+X−C.
```
Combining the two upper bounds yields 2b≥2[3u−d(d−1)]+2D+X. Since X≥0 and X≡d mod 2, the claimed strict threshold is sufficient. This count follows the [sparse exception](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) principle: count each simple exterior site once, rather than treating every possible free-edge contact as a separate bad vertex.
