# Exact erasure radius of a binary Pascal tie-depth mask

The [full-rank counting polynomial](https://github.com/eliottcassidy2000/math/blob/c7a31409a5ef14b5af76c2fa4190047d6a8138e8/research/gilbreath_pascal_full_rank_mask_reliability_20261215.md) counts all allowed depth masks of a given size. For one supplied mask, the adversarial question is different: how many named depths must be erased to destroy reconstruction?

Let M=2^k and use the binary Pascal columns 0,…,r−1. Give depth i a nonnegative erasure cost w_i, taking w_i=0 for an absent row. For r>0 the minimum price of rank loss is
```
D(M,r,w)=min_(0≠f in C(M,r)) sum_(i:f_i=1) w_i,
```
where C(M,r) is the column image on all M depths. Indeed a nonzero column combination becomes invisible precisely when all its currently present nonzero rows are removed. A mask already lacking full rank has distance zero. At r=0 set D=∞; at M=r=1 set D=w_0.

Write H=M/2 and pairs of weights as a_i=w_i,b_i=w_(H+i). The exact recursion is
```
r ≤ H: D(M,r,w)=D(H,r,a+b);
r > H: D(M,r,w)=min(min_i(a_i+b_i), D(H,r−H,min(a,b))).
```
Every vector operation is componentwise. This takes O(M) arithmetic operations and returns a minimum-weight erased set by keeping the winning branch.

Proof: the low columns give the same bit u_i on both rows of a pair. With high columns, the upper block is u_i+v_i, where u is arbitrary and v lies in C(H,r−H). This is Lucas factorization in the top bit. If v=0, a nonzero u pays at least the cheapest doubled pair, attained by a single pair. If v≠0, each location where v_i=1 contributes exactly one exposed bit, and its cheaper endpoint can be chosen independently via u_i; elsewhere put u_i=0. This proves both upper and lower bounds and constructs the ambiguity. Costs can count physical erasures or aggregate repeated depth observations, and the decoder keeps their named rows through the recursion.

With every depth available at unit cost the distance is M / 2^floor(log₂ r), so exactly one fewer arbitrary deletions are always safe, and there is a losing erasure pattern at that threshold. More generally for any supplied mask the exact guaranteed deletion radius is D−1 if D>0. This is a finite binary reconstruction theorem about whichever tie-depths are supplied, not a distribution statement for actual prime ties or a proof that a new terminal edge contains a tie.
