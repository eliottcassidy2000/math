# The half-star band reaches exactly h/2 in large order

The [half-star band proof](https://github.com/eliottcassidy2000/math/commit/5f162d3d0682a6eb0487022ec9e0a64fed0ba23c) extends to every 1≤t≤floor(h/2) when h≥1000, with the same minimum and equality classification. This fills the three terminal rungs; it does not claim the next rung.

Use the notation s=h+t, D=max degree, r=s−D, U_H=disjoint pairs after deleting the actual hub. The existing hub ledger requires proving, for D<h,
```
r(D−2)+(1−2/h) U_H > t(h−2).
```
Only z=h/2−t in [0,3) is new, so 3h/2−3 < s≤3h/2.

For D≥s/3+4 drop U_H. The remaining margin is concave in D. At D=h−1 it equals h−t−3>0. At D=s/3 the margin is (z/3−1)h+2z(z−3)/9 ≥ −h−1; raising D by 4 adds 4s/3−8, making the margin positive.

For D≤s/3−4 use the previous relaxed bound U_H≥r(r+1−2D)/2. This gives lower bound r(r−3)/2−r(s+1−3D)/h. Its derivative on D≤s/3 is at most −2s/3+3/2+(4s+1)/h ≤ −h+10. At s/3 the margin is at least −h/2−4 (use z in [0,3)); decreasing D by 4 pays that debt.

In the middle, |D−s/3|≤4, the old degree-only estimate discards a quadratic contribution. Let d' be the actual maximum degree of H. If d'≤r/3, the usual disjoint-pair bound gives U_H≥r²/6. If d'>r/3, choose its hub. Each of the other r−d' edges can meet at most two of its d' spokes, so U_H≥(d'−2)(r−d')≥(r/3−2)(r−D). Since r≥h−6 and D≤h/2+4, either bound is at least h²/12 for h≥1000. The hub-only margin in this strip is ≥−h−1−4s/3−24 ≥−3h−25 (insert D=s/3+x with |x|≤4), so the quadratic charge dominates.

Thus D=h is forced. The same saturated-hub ledger gives the minimum and equality cases. The displayed extremal configurations are minimum representatives under switching and reversal: singleton switches cannot reduce them and every larger nontrivial cut, or complement of a cut, has weight at least 2s in this range. This proof uses the residual hub only to force saturation; it adds no restriction to the old equality cases.
