# The d+2 rigidity fails for the left edge: sharp diameter 22 at depth three

The [full-profile deletion rigidity](https://github.com/eliottcassidy2000/math/blob/c816b9809f069516b917dfb1e61c0b814eaf5a19/research/gilbreath-sharp-d-plus-two-catalogue-rigidity.md) leaves open its left-edge analogue. Already five integer labels refute that analogue. The minimum diameter is **22**, uniquely attained up to translation by **0,6,10,11,22**. In every four-label deletion the two strict left comparisons, at orders two and three, are down then up. The reverse mixed word, up then down, is impossible on five labels. Here a comparison is right parent minus left parent before applying absolute value.

Write a,b,c,d>0 for the successive gaps of the five labels. On a three-gap row (x,y,z), the left signs are those of y−x and |z−y|−|y−x|. The five gap rows after deleting one entry are
```
 (b,c,d), (a+b,c,d), (a,b+c,d), (a,b,c+d), (a,b,c).
```
For a common down/up profile, the order-two tests give a>b+c and b>c. Testing the second row at order three gives |d−c|>a+b−c, which implies d>a+b (the other alternative is impossible). The last row gives b−c>a−b, or a<2b−c. Conversely these four strict conditions verify all five rows directly. These are a complete description, valid also for real gaps:
```
       b>c,    b+c<a<2b−c,    d>a+b.
```
For integers, b≥2c+2, a≥b+c+1, and d≥a+b+1. Minimizing their sum gives c=1,b=4,a=6,d=11, uniquely. The left comparisons of the five four-label rows in deletion order are (−3,7), (−9,1), (−1,5), (−2,6), (−2,1). The full five-label catalogue itself has left signs down/up/up.

For a common up/down profile, order two forces b>a and c>a+b. The second row at order three gives |d−c|<c−a−b, in particular d>a+b. The fourth then requires c+d−b<b−a. This is impossible since c>a+b and d>a+b. The asymmetry is intrinsic to choosing the left edge; reversing the labels switches which edge is read.

In a larger catalogue with at least d+2 labels, whose ordered (d+1)-selections have a common left profile, these same five tests can be applied to the first five labels: extend each four-tuple with d−3 tail labels. Thus the first two signs of its left profile cannot be up/down, even though they may be mixed. The full-profile result cannot simply be imported after erasing interior comparisons. This is a statement about deletion catalogues, not a realization of any particular gap pattern in consecutive primes and not Gilbreath's conjecture.
