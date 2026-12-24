# A parity repair for the order-nine golden observer

Let F_T(x)=1+c_1 x+c_2 x²+c_3 x³ count disjoint directed odd-cycle packings for an order-nine tournament, so H=F_T(2). Put τ²=τ+1 and write F_T(τ)=a+bτ. Let S_8 be the sum of the quadratic coefficients on the nine eight-vertex deletion cards. Each card's exact golden value determines its quadratic coefficient (the coefficient of 1 in its golden value minus 1). Thus one need not keep the labels, or even the full deck, to read S_8.

If d_33 and d_35 count the parent’s packs of two triangles or a triangle and a pentagon, then c_2=d_33+d_35 and

    S_8=3 d_33+d_35 = c_2+2 d_33.

The first equality counts deletions outside the occupied support: 3 choices for a six-site pack, one for an eight-site pack. Hence c_2≡S_8 mod 2. Reduction at τ gives c_3=a−1−c_2 and c_1=b−c_2−2c_3. Therefore

    H = 4a+2b−3−2c_2 ≡ 2b+1−2S_8 (mod 4).

Any home golden collision with odd multiple of x(x²−x−1) is broken by just this one parity bit of the eight-card deck. An even multiple is not excluded by the argument; full reconstruction from the nine named cards remains open here.

## Replaying the existing witnesses

For the [strongly connected order-nine pair](https://github.com/eliottcassidy2000/each-problem/commit/44c7b7138a331b6b21693566d377fd2e41cd70ec), independent direct path traversal and a subset zeta sum give the nine quadratic coefficients in label order:

    12,15,1,12,11,8,8,10,29     sum 106      H=601
     2,18,10,21,3,6,24,21,6     sum 111      H=599.

Their unordered quadratic decks already differ. For the [ordinal-sum witness](https://github.com/eliottcassidy2000/each-problem/commit/3060f74809fb8de4bb4c73b65338c44c13e41385), S_8=9 in the three-triangle sum (class 27) and S_8=12 in the two-four-vertex sum (class 25). This also distinguishes them by the single parity bit.

## An exact repair with one further aggregate

Let S_7 be the sum of the quadratic coefficients over all 36 seven-vertex cards. Only a six-site pack survives, and each survives on exactly three of these cards. Therefore S_7=3d_33, so parent golden value plus the two unlabeled sums S_8,S_7 give exact H:

    H = 4a+2b−3−2S_8+4S_7/3.

This does not claim that the additional aggregate is necessary.

The [Plasma first-letter domination step](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L726-L769) needs domination uniform in the block width in order to recover full product structure. The parity bit here only recovers one finite quotient. Both calculations distinguish a read that proves a specific projection from one that determines every hidden coefficient.
