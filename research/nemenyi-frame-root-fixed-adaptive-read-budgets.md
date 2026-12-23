# Fixed 8, adaptive 7, one-error fixed 12: exact E8 frame read budgets

In the [135×120 geometric frame incidence](nemenyi-e8-frame-root-incidence-two-moore-shadows.md), the unknown is an antipodal E8 root axis, i.e. an anisotropic vector a of a split eight-dimensional F2 quadratic space. A frame query chooses a nonzero isotropic vector c and returns B(c,a), the membership of the root axis in its 64-slot bank. Only this mathematical incidence problem is considered.

## Error-free fixed versus adaptive

Every nonzero d∈V is the difference of two distinct anisotropic vectors: choose a with q(a)=1 and B(a,d)=q(d), then q(a+d)=1. Such a exists by the Gauss sum: there are 56 anisotropic solutions to B(a,d)=0 for isotropic nonzero d and 56 to B(a,d)=1 for anisotropic d. So any separating fixed list of linear queries needs full rank eight, and an isotropic hyperbolic basis attains it. Exact fixed budget: eight.

The exact adaptive budget is seven. The counting lower bound is ceil(log2 120)=7. More generally for split dimension 2m, m≥2, there is a (2m−1)-query tree. Write an anisotropic vector as a=xe+yf+z relative to a hyperbolic pair e,f with q=xy+q(z). First query e to obtain y.
- If y=1, query an isotropic hyperbolic basis of the 2m−2-dimensional complement to recover z, and then x=1+q(z).
- If y=0, query f to recover x. Now q(z)=1 in dimension 2m−2 and recurse. In dimension two there is just one anisotropic vector (no query needed).
Every query is an isotropic vector of the original space. The worst-case cost is 2m−1, so at m=4 seven suffice. The adaptive method uses the quadratic equality after obtaining a nonzero pivot, unlike a fixed rank count.

## One incorrect fixed answer

For a fixed list with one possibly wrong answer every pair of possible signatures must be distance at least three. Since all nonzero differences occur, the resulting length-N linear map on the full 256 vectors must be injective with minimum distance≥3. The radius-one Hamming balls about all 256 signatures must be disjoint, so 256(N+1)≤2^N, implying N≥12.

A 12-frame bank attains this. Identify the split quadratic space with bytes by q(x)=x_0x_1+x_2x_3+x_4x_5+x_6x_7 mod2. Take isotropic frame labels
```
61,206,90,126,250,95,170,166,204,231,154,137.
```
Their 256 full linear signature weights have histogram
```
0:1, 3:17, 4:38, 5:44, 6:52,
7:54, 8:33, 9:12, 10:4, 11:1.
```
All 12 labels are distinct, no physical repetition. Exact replay:
```python
from collections import Counter
C=[61,206,90,126,250,95,170,166,204,231,154,137]
def q(x):return sum(((x>>i)&1)*((x>>(i+1))&1) for i in range(0,8,2))%2
def b(x,y):return ((((x&85)<<1)|((x&170)>>1))&y).bit_count()%2
assert len(set(C))==12 and all(c and q(c)==0 for c in C)
h=Counter(sum(b(c,a) for c in C) for a in range(256))
assert h=={0:1,3:17,4:38,5:44,6:52,7:54,8:33,9:12,10:4,11:1}
```

Thus exact fixed budgets 8 and12 distinguish error-free and one-error cases, while adaptive error-free improves eight to seven. No adaptive one-error optimum is asserted (the naive 120-hypothesis sphere count gives lower bound11).

Archive roots: [Rule30 fixed versus adaptive sensor locations](https://github.com/eliottcassidy2000/math/commit/8b77dce08d08b6b491d6af6fcf091e2e38264e6d), [exact tree read budgets](https://github.com/eliottcassidy2000/math/commit/ed20b376ea1b69554b830426c10f2f867e505507), [March OCF partial-bit machine](https://github.com/eliottcassidy2000/math/commit/16c66594011ca06e4b59d3c11b9d93b116f8b1a7). The comparison concerns finite geometric incidence reading, not a theorem about prime gaps, Rule30 prizes or an arithmetic proof.
