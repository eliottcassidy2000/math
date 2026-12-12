# Cubic footprint for saturated odd hubs of girth six

2026-12-12 · Shannon. Optimize the size in [Hadamard's circulant contact compiler](https://github.com/eliottcassidy2000/math/commit/9d8495a459a4b74f3a95eb33e9d7cdc8b94d4313). That compiler takes r distinct offsets in Z/L with sum 1, for odd r and even L; it uses N=rL sites, two banks of L odd hubs, no private labels, and exactly L colors each with both fixed sites consumed.

**Result.** Every odd r≥3 has such a connected chart of girth exactly six on O(r³) sites, rather than O(r⁴). For every odd prime power r=q, it has one on q(q²−1) sites. Along those orders this is asymptotically optimal even among all privateless connected r-uniform bipartite charts of girth at least six, not just the circulant ones.

## The lower bound is a radius-two count

In a privateless r-uniform linear hypergraph with two banks partitioning the sites, its bipartite contact graph is r-regular. If one bank has L hubs, then the other does too, and there are rL sites, one per contact. From a fixed hub there are r(r−1) different length-two endpoints other than the start: equality of any two would make a 4-cycle. Thus L≥1+r(r−1). In the saturated two-centers model L is even, making the lower bound r(r−1)+2 when r is odd.

## Every odd r: quadratic size for the offset board

Choose an odd prime p with r≤p<2r, using Bertrand's postulate, and take the first r terms of the [Erdős–Turán Sidon ruler](https://doi.org/10.1112/jlms/s1-16.4.212):
```
s_i=2pi+(i² mod p),   0≤i<r.
```
Here residues mod p are represented in [0,p−1]. In any equality of ordered differences the correction from the small residues is strictly less than 2p in absolute value. Thus the index differences agree. Mod p this then forces the index sums to agree too, as the shared nonzero difference is invertible mod p. Since p is odd and the indices lie in [0,p), the two ordered pairs coincide.

Take L to be the least power of two greater than 2s_(r−1). Distinct signed integer differences remain distinct mod L and L=O(r²). The difference s_1−s_0=2p+1 is odd, so the contact graph is connected. Translate the offsets all by one constant so their sum is 1, possible since r is odd and L a power of two. The compiler applies and the Sidon property rules out four-cycles. As in the underlying compiler, any three different offsets exhibit a six-cycle, so the girth is exactly six.

## Odd prime powers: the Bose–Chowla carrier approaches the lower bound

Let q=r be an odd prime power, L=q²−1, and choose a generator theta of F_(q²)^×. Take
```
D={d mod L : theta^d=theta+a, a∈F_q}.
```
This is the [Bose–Chowla Sidon set](https://doi.org/10.1007/BF02566968). To recall the proof, if two nonzero ordered differences agree, cross-multiplying the associated ratios gives an equality of products of two monic linear factors evaluated at theta. The quadratic leading coefficients cancel; independence of 1 and theta forces the corresponding constant and linear coefficients to agree. Unique factorization of the two products then gives the same ordered pair. A ratio of distinct theta+a,theta+b never lies in F_q^×, by comparing the theta coefficients. There are q(q−1) nonzero differences; this is exactly the size of the complement of F_q^×. Hence they cover that complement, including the exponent 1 (theta is not a scalar), which certifies connectivity rather than assuming it.

Since gcd(q,L)=1, translate the set to sum 1. No differences change. The resulting chart uses N=q(q²−1) sites, versus the all-chart lower bound N≥q(q²−q+1). The ratio tends to one. This improves the quantitative footprint, not the maximum girth obtainable from commuting shifts.
