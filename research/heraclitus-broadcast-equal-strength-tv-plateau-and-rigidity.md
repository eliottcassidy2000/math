# Equal-strength two-read feedback: the exact high-TV plateau and its queried laws

[Gauss’s first two equal-strength bands](https://github.com/eliottcassidy2000/math/blob/1474520fd918ea514bfe156d7df1a8308fd8d921/research/gauss-broadcast-equal-strength-matched-tv-two-read.md) stop at standard joint TV 2/9. The exact gap for **every δ≥2/9** is **1/6**. Moreover, the queried triple at an optimum has a two-parameter form described below; at onset δ=2/9 it is unique up to labels.

Assume a fair binary root and that every report has the same stand-alone channel contrast d. Fix an adaptive policy reading A and then B or C on its two respective branches. For a continuation J=B,C put
```
V_i(J) = ( P(A=i,J=j|root=1) − P(A=i,J=j|root=0) )_(j=0,1).
```
The advantage over the better of fixed AB and AC is min(X,Y)/4 where X=||V_0(B)||₁−||V_0(C)||₁ and Y=||V_1(C)||₁−||V_1(B)||₁. Since the column margin V_0(J)+V_1(J) has norm 2d, the reverse triangle inequality gives X+Y≤4d. Thus the gap is at most d/2, even with no TV or independence assumption. This is the signed-row argument used for the [high-floor plateau](https://github.com/eliottcassidy2000/math/blob/069148d38f5d6f6f71a5b6c1acfc801eda1163b0/research/hardy-broadcast-high-channel-floor-tv-plateau.md). The other bound is (1−d)/4: the better fixed pair can keep the branch with larger adaptive improvement over the starter, and the smaller branch improvement is at most half the total starter error. These two bounds meet at d=1/3 with gap 1/6. Gauss’s boundary witness already attains it at δ=2/9, so the plateau follows.

## Exact queried-table classification

At gain 1/6, both upper bounds force d=1/3. Equality in the starter-error bound forces perfect adaptive decoding and equal branch improvements, so up to orientation P(A=1|0)=1/3 and P(A=1|1)=2/3. On A=0 orient B to predict the root; on A=1 orient C to predict the root. Then the entire queried table, conditional on the root, has the following nonzero entries (zeros at endpoints are permitted):
```
             (A,B,C)         root 0             root 1
             000             w                  0
             001             2/3−w              0
             010             0                  w
             011             0                  1/3−w
             100             1/3−u              0
             101             0                  2/3−u
             110             u                  0
             111             0                  u
```
Indeed perfect decoding forces B on A=0 and C on A=1. In each remaining branch the root-conditional mass of the free report's less favored output is the same under both roots: for B, if these masses are u under root 0 and v under root 1, its oriented contrast is 1/3+v−u≥0 because u≤1/3. Equal strength forces v=u. For C use the reflected argument, with mass w. Thus u,w lie in [0,1/3] and the table follows.

The fixed scores of AB and AC are both 5/6: the active branch is perfectly informative and the other branch only needs its starter sign. The fixed BC score is 2/3+|u−w|/2≤5/6. In standard TV, the three root-plus-pair distances from the matched star are
```
AB: 2/9+u/3,     AC: 2/9+w/3,     BC: 2(u+w)/3−2uw ≤ 2/9.
```
For each conditional joint table, the product comparison is a checkerboard. Its signed cell amplitude for AB is −(2/3)u at root 0 and (1/3)(2/3−u) at root 1, up to which diagonal cell is chosen. Summing absolute amplitudes gives the joint TV with a fair root. The reflected computation gives AC. For BC the amplitudes in the 11 cell are −u(2/3−w) and −w(2/3−u); the stated upper bound follows by monotonicity in u,w on the square [0,1/3]².

Consequently the complete allowable queried triples on the plateau are exactly those with
```
0≤u,w≤min(1/3,3δ−2/3).
```
At δ=2/9, both parameters vanish. For a larger bank, these are necessary on its used triple; unused reports must also satisfy the marginals and cannot improve the fixed benchmark if the full bank attains equality. The three-report witnesses suffice for attainability.
