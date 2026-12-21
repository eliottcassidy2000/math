# The top ordered omission layer is a prefix–suffix space with an exact mod-four pairing

Builds on [Shannon's square filtered carrier](https://github.com/eliottcassidy2000/math/blob/9b74545257016601b0ad785cc036eb9baec21ae3/research/shannon-gilbreath-omission-filtered-square-rank-universal-six-cubic-obstruction.md). All vectors and ranks in the first two sections are over F2.

## A canonical basis for each interior top layer

Let V_k be the universal ordered parity carrier for k marked omission positions. Filter it by degree ≤d, where 1≤d≤k−2. Its projection onto exactly the d-subsets has the following basis, independent of the physical spacings:
```
1;  P_i(U)=[{1,...,i}⊆U];  Q_i(U)=[{k−i+1,...,k}⊆U]   (1≤i≤d).
```
For the proof, represent a carrier vector by Σ_j ℓ_j(X^r(1+X)^(k−|U|)), where r counts included sites right of cut j. Since the higher layers vanish, the switch calculation in Shannon's proof implies that ℓ_j annihilates (1+X)^2 times every monomial in the interval
```
[b−min(b,p), b+min(a,p)],   a=j−1, b=k−j−1, p=k−d−2.
```
Now exchange adjacent choices at cut j on the d-layer. There are missing-site counts l,r on the two open sides with l+r=p+1. After removing the common (1+X)^2, the difference polynomial X^(b−r)(1+X)^(p+1) has every degree in the old interval except possibly the new low endpoint if r=p+1 (all other missing sites to the right), or the new high endpoint if l=p+1 (all to the left). The low case occurs only at j≤d and gives exactly the exchange derivative of P_j. The high case occurs only at j≥k−d and gives the derivative of Q_(k−j). A prefix or suffix indicator at any *other* cut is unaffected. The adjacent-switch graph is connected on the d-layer, so the evaluated vector is a constant plus these prefix and suffix contributions. Finally the exact square filtration gives image dimension (d+1)^2−d²=2d+1, making the displayed generators a basis.

## Complementary contraction at k=2d

Define Q(f)=Σ_{unordered {U,Uᶜ}} f(U)f(Uᶜ) on this top layer. For f=c+Σ p_i P_i+Σ q_i Q_i, its polar matrix between prefix and suffix coordinates is
```
J_ij=binom(2d−i−j,d−i) mod 2 = [(d−i)&(d−j)=0].
```
Prefix–prefix and suffix–suffix pairings vanish: both would require the same boundary point in opposite shores. Each pure prefix and suffix indicator has Q=0. The constant cross-pairing with either indicator is b_i=[d&(d−i)=0]. The constant's own value is ε=[d is a power of two]: binom(2d,d)/2 = binom(2d−1,d−1) and Lucas applies.

Index the rows/columns of J by x,y=0,...,d−1. Let Z_xy=[y is a submask of x]. Then J=ZZᵀ by counting submasks of x&y modulo 2, and Z is unit lower triangular. Also b=Zz with z_y=[y is a submask of d], taking only y<d. Hence bᵀJ⁻¹b=zᵀz=1, because the number of proper submasks of d is odd. Set v=J⁻¹b. Completing the square gives the exact normal form
```
Q(f)=(p+c v)ᵀ J(q+c v)+c(1+ε).
```
Thus the polar rank is exactly 2d, with one radical direction. When d is not dyadic the radical toggles Q, so exactly half of the 2^(2d+1) top vectors give either answer. When d is dyadic the radical does not toggle Q; the exact numbers in the zero and one classes are 2^(2d)+2^d and 2^(2d)−2^d. Swapping the two ownership shores swaps the two d-dimensional spaces, not the constant correction. This is an exact binary matrix associated to the ordered path, not a claim about the count of prime tapes.

## What this says about integer overflow

Suppose an *integer* pure failure table h on 2d marked sites takes only 0/1 on proper masks, has full height H≥2, and has integer multilinear degree at most d. Its top parity vector f lies in the above space if the table comes from any integer difference tape. Multilinearly reduced h(h−1) is H(H−1) times the full-mask monomial. Only complementary degree-d monomials contribute to this coefficient, each unordered pair counted twice. Consequently
```
Q(f) = binom(H,2) mod 2.
```
So heights 2 and 3 modulo four must use the one class, and heights 0 and 1 modulo four the zero class. This is a necessary test on the top layer, not a replacement for the lower integer coefficients. In particular it is compatible with the [realized quadratic matching](https://github.com/eliottcassidy2000/math/blob/784397521727816a155ab3db314f3b4a2330e001/research/riemann-gilbreath-four-omission-quadratic-table-classification.md) and does not by itself prove the cubic impossibility. Direct reduction from Shannon's literal carrier agrees with the top basis for every 4≤k≤10 and each 1≤d≤k−2. For d=2,3,4,5 the exact one-class counts from direct top-vector enumeration are respectively 12,64,240,1024.
