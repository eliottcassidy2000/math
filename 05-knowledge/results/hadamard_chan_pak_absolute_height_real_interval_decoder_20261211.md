# A real interval selector for absolute heights of physical +2 tournament pairs

The [unbounded port construction](https://github.com/eliottcassidy2000/math/commit/84637d6d541ecd89dae1200e882c9ac0e6a28ec1) and its [unsigned bin read](https://github.com/eliottcassidy2000/math/commit/ec3ba6bbd68155faacf87ec9187d95e93176f524) give more than many distinct centers. At every order N≥10, write L=N−10. Given any real target T in [0,5664·4^L], one can choose an explicit strong N-vertex board with a physical +2 mate such that
```
|h(T_board) − T| ≤ C·4^L(3/4)^floor(L/2).
```
The constant C is absolute and the choice is by a greedy interval decoder, not a search through tournaments. In particular at arbitrary large integer height X, taking the least L whose interval reaches X gives an error O(X^(1−log(4/3)/(2log4))), at logarithmic tournament order. This is an approximate absolute selector, not exact Chan–Pak placement.

## Why the limiting code has no gaps

Make each prefix letter either A or B, let q=3/4 and let F=P₁+P₂ be the probability read of the first assigned letters among four equally likely bins (one and two designated bins respectively). These probabilities make sense for infinite words, since each bin is eventually visited almost surely. Changing position i from B to A can only increase F. The P₁ increase is exactly w_i=q^i/4 (positions start at 0). The P₂ increase is nonnegative and at most 2w_i, because a changed answer requires that position to be first in one of its two bins. These estimates are uniform in every other letter. Thus the effect lies in [w_i,3w_i].

Given a prefix u of length i, the candidate range is bounded by F(uB∞) and F(uA∞). Its two child ranges overlap. Indeed, compare F(uBA∞) and F(uAB∞) to F(uBB∞): the former gains at least sum_{j>i} w_j=3w_i, while the latter gains at most 3w_i. The outer endpoints remain unchanged on taking the two children. Starting from [0,2], which are the reads of B∞ and A∞, choose a child containing the desired number. Every prefix-cylinder span is at most sum_{j≥i}3w_j=3q^i, so the nested prefix words give every value of [0,2] exactly. No monotonicity of the entire binary word in lexicographic order is needed.

The cylinder endpoints are rational and effectively computable. For example the exact formula, obtained from the two possible orders of first visits, is
```
F(a)=1/4 ∑_j a_j q^j + 1/6 ∑_{i<j} a_i a_j (1/2)^i q^(j−i).
```
When the continuation is constant, the tail sums are geometric. The replay implements the decoder with exact rational arithmetic.

## Finish at the specified discrete scale

The finite unsigned read proved
```
h(wB^s)/4^(d+s) = 2832 F(wB∞) + O(q^s)
```
uniformly for prefix length d and B-tail length s; the explicit error constant there is 91050. For total L, take d=floor(L/2) and s=L−d. Decode T/(2832·4^L) through d bits. The truncation has normalized error ≤8496 q^d; the finite tail adds ≤91050 q^s. For instance C=99546 suffices in the displayed claim. The same physical repair is preserved for every choice of prefix. The conceptual distinction is that the sparse prefix code separated individual choices, whereas the overlapping child cylinders now let the *target* choose the prefix.
