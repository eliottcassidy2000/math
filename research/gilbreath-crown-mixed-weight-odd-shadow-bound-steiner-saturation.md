# A uniform mixed-weight crown bound and its Steiner equality law

The [eleven-wheel shadow proof](gilbreath-crown-eleven-wheel-exact-witt-rigidity.md) has a closed-form version. In the two-directed-witness crown compiler let A(n) be the maximum number of pairs on n wheels, with arbitrary row weights. For m≥2 put
```
M = binom(2m+1,m−1)/m = binom(2m+1,m)/(m+2).
```
Then A(2m+1)≤floor(M) and A(2m+2)≤2 floor(M). **When M is integral, exact saturation occurs if and only if there is a Steiner S(m−1,m,2m+1) or S(m,m+1,2m+2), respectively.** Every saturating bank is one of those designs, up to complementing ranks as appropriate. This is a compiler result, not a full classification for lengths where the packing number falls below the bound.

## Lift the shadows, then use the first break in colex

The directed condition |F−G|,|G−F|≥2 says that all immediate lower shadows of all row sets form an antichain. Split into x rows of weight at most m and y rows of weight at least m+1. Lift the low shadows up to rank m−1 and the high shadows down to rank m. By counting maximal chains, the resulting families have sizes at least mx and (m+1)y: the ratio w/binom(2m+1,w−1) is minimized in either weight range at its central endpoint. No lifted low set can lie in a lifted high set. Thus if K denotes the minimum upper-shadow size from rank m−1 to rank m, then
```
K(mx)+(m+1)y ≤ binom(2m+1,m).
```
Complement all row supports if needed so x≥y, and note x≤M by the low rank's size.

If x+y≥M, then x≥M/2. By [Kruskal–Katona](https://www.renyi.hu/~ohkatona/paper_81.pdf), K(mx) is computed by taking the lower shadow of the first mx sets in colex at rank m+2 (complements). This initial segment contains all rank-(m+2) sets not using the last coordinate: their proportion is (m−1)/(2m+1)<1/2. Write the rest as that coordinate joined to a rank-(m+1) family on the first 2m points. The immediate lower shadow separates into the entire rank m+1 without the last coordinate, and the shadow of this latter family with it.

Normalized matching from rank m+1 to m on 2m points gives a shadow-size ratio at least (m+1)/m. Hence K(mx) is at least the line of slope (m+1)/m in mx passing through the full-family endpoint, i.e.
```
K(mx) ≥ M+(m+1)x.
```
The bound is strict when M/2≤x<M: the normalized matching is strict for any nonempty proper family since its adjacent-rank incidence graph is connected and biregular (equality would separate off a nonempty connected component). Now the displayed disjointness test forces x+y≤M, and equality forces x=M,y=0. The chain bound at x=M also forces every row to have weight m, because every smaller weight gives strictly more chain mass. The mx distinct immediate shadows then fill rank m−1 exactly, which is the Steiner condition. Its converse is immediate.

## Even length by splitting

Split on any last bit and puncture it. Each of the two shortened banks obeys the odd bound. At total 2M both shortened banks at every coordinate saturate, so have weight m or m+1. Original rows then have weights m,m+1,m+2. If an original row has weight m, it must sit in a zero-bit side at every queried coordinate, since weight m−1 cannot saturate a shortened bank. For each coordinate outside that row the zero-bit side would consist of M original weight-m rows. All such rows must therefore avoid every coordinate outside the original row, allowing only one. This is a contradiction. Complementing excludes weight m+2 also. Thus all original rows have weight m+1 and their distinct immediate shadows cover rank m exactly by count. The converse is again the stated Steiner system.
