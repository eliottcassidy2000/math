# Only one missing path edge can be repaired by base reports

For any selection of positive omission orders at fixed N+1 points, retain both endpoints. Let U be the union of the enabled adjacent edges. The bank spans full relative interior parity if and only if
1. U contains every noncentral edge; and
2. if N is odd and the central edge is missing from U, some chosen order has base crossing bit 1 at that edge.

For even N there is no central edge, so the full-bank problem is **exactly** edge cover by order masks despite the possible extra base direction at an individual order. For odd N=2b+1 the central edge is i=b and its base crossing bit at order m is explicitly
```
1                         if m>=b;
1[(b AND (b-m))=0]        if m<b.
```
Thus full-report bank checking at any width is an ordinary edge-mask union check, after adding the center to each mask with an enabled base crossing. In particular, any bank reaching full rank can choose a basis using at most **one** base report. This is a parity criterion, not an integer overflow test.

## Proof

Use the [fixed-order path basis](https://github.com/eliottcassidy2000/math/blob/7388a9ae3c01f0b00f861115708ae0b982a49a0c/research/heraclitus-gilbreath-fixed-order-omission-coefficient-rank-path.md). Relative parity has the path edge basis. In that basis the coordinate of any report at edge i is its prefix XOR through position i. A base report plus its reflection belongs to its own order's adjacent-edge span, because first-m and last-m omissions are joined by adjacent swaps. After quotienting by U, therefore, every base report is fixed by reflection of the remaining edge coordinates.

If a noncentral edge is missing, its (distinct) reflected edge is missing. Every quotient base has equal coordinates across those two edges, so their two-dimensional coordinate plane cannot be spanned. This is the exact obstruction behind the [reflected-cut bound](https://github.com/eliottcassidy2000/math/blob/290f381d007d8f0a451ba1344677aec74d08fd3c/research/hadamard-gilbreath-pre-mersenne-order-optimum-reflected-cuts.md). More generally a bank with j missing reflected pairs has rank defect at least j. If only the center is missing, quotient dimension is one; one crossing base report is both necessary and sufficient.

For m≤b, apply the base prefix identity from the [all-width proof](https://github.com/eliottcassidy2000/math/blob/6766a516dd869379c1d83db26965b6f3329abe6c/research/littlewood-gilbreath-omission-order-popcount-all-widths.md): the answer is binom(2b−m,b) mod 2. Lucas gives the displayed condition, including m=b. For m>b, all positions z≤b lie in the first m interior positions or at the left endpoint. The base transposed indices at position z≤b are u=2z−m and v=N+1−2z. Their sum is N+1−m. The base is 1 iff u is a submask of N+1−m. The relevant u have parity m, which is also the parity of N+1−m. Therefore after dividing away that bit, the crossing sum is the number of submasks of
`L = floor((N+1−m)/2) = b+1−ceil(m/2)`
not exceeding L−1. There are 2^popcount(L)−1, odd since L≥1. This establishes the heavy half of the formula.

The direct transposed selector agrees for all 39,798 order/width pairs with odd N from 5 through 399.
