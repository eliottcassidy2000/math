# The e=2 completion clock has an exact logarithmic dyadic discrepancy

Write δ(T) for the extra normalizer rounds after T+3, for p≥5 and e=2. Fix d≥1. Let A_d(N)=#{1≤T≤N : δ(T)≥d}, and let D_d be its natural density. Use [Weil's disjoint residue construction](https://github.com/eliottcassidy2000/math/blob/8c628918291c5f8b958056893fda3a3f4a4f5609/research/weil-e2-completion-delay-density.md): a source i triggers at T=i+m·2^(i+d) for integral m≥1. Reduce by deleting all progressions contained in an earlier unrestricted progression. Let B_d(x) count the retained indices in [0,x].

**The retained indices are exactly the heights that do not trigger:** i is retained iff δ(i)<d, taking δ(0)=0. Indeed i is discarded iff i=j+m·2^(j+d) with j<i and m≥1, exactly the positive-multiple test that triggers δ(i)≥d. Deletion for this reason is also valid on the restricted positive-multiple progressions: every actual point of the discarded progression is already beyond the first hit of the earlier one. Thus the surviving progressions are genuinely disjoint and lose no points at the lower endpoints.

The exact count and density are
```
A_d(N) = Σ_(i retained) max(0, floor((N−i)/2^(i+d))),
D_d = Σ_(i retained) 2^(−i−d).
```
Each of the at most max(0,floor(log₂N)−d+1) small-modulus terms loses at most 1+i/2^(i+d), and the sum of the offsets is at most 1 for d≥1. The inactive tail is at most 2. Consequently A_d(N)=D_d N+O(log(N+1)) uniformly in d.

At N=2^K with K≥d the loss from every retained positive index i≤K−d is exactly one, while index zero loses nothing. So the sharper identity is
```
D_d 2^K − A_d(2^K)
  = B_d(K−d) − 1 + 2^K Σ_(i>K−d retained) 2^(−i−d).
```
The final term is between zero and one. The self-indexing identity B_d(x)=1+x−A_d(x) now yields
```
D_d 2^K − A_d(2^K)
  = (1−D_d)(K−d) + O(log(K−d+2)).
```
Thus for any fixed d the logarithmic counting error is genuinely sharp on every dyadic sequence, with coefficient exactly the density of the *complementary* event. In particular the extra-round-one deficit is about 0.183334287 times K at height 2^K. This concerns the family of exact stopping times, not the taller ordinary Aut towers.
