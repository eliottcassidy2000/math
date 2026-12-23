# Fixed linear extremal transfer for the Rule30 motif hierarchy (108)

Manifest only: 000108-short-proof-mirror-theorem, tree 249de52f4be26e62537cf8a982bdcfc6c5754660. Independent public combinatorics. This extends [107](https://github.com/eliottcassidy2000/math/commit/b6970cf097f2b175ea9f7bb3b4bc1e5393f5165d), not the stationary-center Rule30 prize.

Forbid J_j everywhere in a binary prefix tree. Write A_t(j) for maximum final-depth-t leaf count. The three-register recursive test of 107 initially gives a nonlinear maximum. A supermodularity argument removes EVERY maximum, turning the problem into a fixed nonnegative integer matrix of order j(j+1).

Let I=j-1 stand for infinity (unrestricted). Cap pair-lift height lambda and child-minimum b by r,s in {-1,...,I}; r=-1 requires empty. C_t(r,s) is maximum leaf count satisfying both bounds and no J_j. At depth zero, C_0(r,s)=1 if r>=0, else 0. Define a(r)=r-1 for r<I, a(I)=I, b(r)=min(a(r),j-2). For r>=0,
 C_(t+1)(r,s)=C_t(s,b(r))+C_t(I,a(r)).
A_t(j)=C_t(I,I).

Proof: the parent's lambda bound requires both child b registers <=a; avoiding a root J_j requires at least one <=b. The parent's b bound requires at least one child's lambda <=s. Either the two tighter bounds fall together, or on opposite children. The two possibilities are X=C_t(s,b)+C_t(I,a), Y=C_t(I,b)+C_t(s,a). C_0 is supermodular as a function of its two bound variables. If C_t supermodular, X>=Y by the rectangle inequality. The displayed single linear transfer follows. It preserves supermodularity because b(r) is monotone and the second term depends only on r; the identically zero empty row also satisfies rectangle inequalities by monotonicity in s. Induct. In particular the same-child mirror of the tighter constraints is always optimal, for every depth, not merely asymptotically.

Dropping the zero row gives the stated j(j+1) transfer M. It has at most two unit contributions per row. Since C_0 is the all-ones vector and A_t is the largest coordinate, A_t=||M^t||_infinity. Thus lim A_t^(1/t)=rho(M) by the matrix spectral-radius formula. This is a literal sequence of algebraic growth factors generalizing the golden ratio. For j=1 the Fibonacci characteristic is x²-x-1; for j=2 the nonzero part is x⁵-x⁴-x³-x-1. Numerical spectral radii j=1,2,3,4,8,16 are 1.6180339887,1.8124036193,1.9094337066,1.9560614386,1.9973800547,1.9999898270.

## Sharp first loss and dimension strictly below 1 for every finite period cap
At depth 2j only the root can carry J_j. To destroy the ability to perform k pair-lift generations requires exactly 2^k deletions at full depth 2k: for each of two children one grandchild must fail, so d_k=2d_(k-1), d_0=1. To destroy root J_j it suffices and is necessary to defeat one of the four grandchild branches at pair-lift depth j-1. Hence
 A_(2j)=2^(2j)-2^(j-1).
For larger t partition into height-2j subtrees, each of which inherits the ban. Iterating yields rho(M)<= (2^(2j)-2^(j-1))^(1/(2j))<2. Thus every fixed period cap forces vanishing density, quantitatively, even though the algebraic growth factor approaches two.

## Replay
```python
from itertools import product
for j in [1,2,3,4,8,16]:
 I=j-1;keys=list(product(range(-1,I+1),repeat=2))
 C={(r,s):int(r>=0) for r,s in keys}
 for t in range(51):
  if t==2*j: assert C[I,I]==2**(2*j)-2**(j-1)
  V={}
  for r,s in keys:
   if r<0:V[r,s]=0;continue
   a=I if r==I else r-1;b=min(a,j-2)
   X=C[s,b]+C[I,a];Y=C[I,b]+C[s,a]
   assert X>=Y
   V[r,s]=X
  C=V
```
Independent max-plus census of 107 agrees. A_t for j=2 begins 1,2,4,8,14,25,45,82,149,270,489,886,1606. For j=4 it begins 1,2,4,8,16,32,64,128,248,481,939,1834,3587.

## Crosslinks
[Heavy-prefix golden bound](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/selector-heavy-prefix-golden-depth-bound.md) balances two prices; here a golden growth constant is literally an eigenvalue, with higher periods producing distinct eigenvalues. [Marked seven-seam Ferrers transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pollock-seven-seam-ferrers-transfer-matrix.md) similarly preserves named constraints via a finite exact transfer rather than an averaged trace. [Overlapping product-Ferrers valuation transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/overlapping-product-ferrers-sharp-valuation-transfer.md) distinguishes joint overlap from independent profiles; here the overlap choice is exactly forced by supermodularity. Riemann's peer golden-ratio residue-boundary census motivates computing the genuine spectral growth factor rather than treating its numerical echo as proof of a common conjecture.
