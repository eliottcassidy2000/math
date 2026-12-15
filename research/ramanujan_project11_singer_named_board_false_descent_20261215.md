# A named cyclic board can report full false descent from an irreducible Singer packet

This answers the projection-before-descent question from the [lift-difference test](https://github.com/eliottcassidy2000/absolute-shtuka/commit/88c483dd26beebeda02f5a39212a2b8f741ed7e1) using the [Singer coefficient banks](https://github.com/eliottcassidy2000/math/commit/5504ba8b164a3191335214f6761e1166cbd036af). The complementary [consecutive Moore threshold](https://github.com/eliottcassidy2000/absolute-shtuka/commit/eb1f8bcd43f2b8338f2c8763b05dfe74c691f416) applies before and after a read; the thresholds need not match.

Take a rank-r Singer witness with r independent base-field coefficients in a named r-slot chart, and retain d<r consecutive phases. Its genuine core is zero. Let T be any base-field linear read of rank s on this chart. The resulting packet has coefficient rank exactly s: the original coefficient list is a base-field basis, so every relation of the projected coefficient list is exactly a row relation of T over the base field. Therefore:
```
d < s:   projected core is zero;
s ≤ d:   projected core is the entire s-dimensional read image.
```
For the first line, any d+1 consecutive projected Moore rows are independent when d<s. Intersect two adjacent d-row windows to keep exactly their d−1 common rows; shifting and intersecting successively reduces the common run to zero. For the second line, s consecutive rows span the whole fixed read image. Thus the incompatible-lift space has dimension either zero or exactly s, and s=r−1 can be attained with just one lost slot.

**Named cyclic marker.** Let N>=3 be odd and p∤N. Use r=N and choose a binary Singer packet when p=2 (more generally use the p-ary packet). In its base-field coefficient chart write the polynomial
```
h(z) = u_(N−1) P_N(z) + Σ_(j=0..N−2) u_j z^j,
P_N(z)=1+z+...+z^(N−1),
```
with (u_j) a basis of its rank-N coefficient space. This is a unit triangular change of the coefficient chart. The nontrivial cyclic board T:h↦h(z^Q) mod P_N, Q=p^m, has rank N−1 and misses exactly the P_N direction on degree ≤N−1, by the [powered-board kernel](https://github.com/eliottcassidy2000/math/commit/1bec79ec78c4ecbd60654ef87cac5f6d7e000b19). Keep the first N−1 phases. The board reports N−1 apparent base-field directions and **none** lift to a shared full row. Already N=3, p=2, ambient degree 7 gives two false directions from two reads.

The needed read is defined over the base field but not equivariant for the linear Singer action on the moving Moore chart. A compression that really is equivariant for that irreducible module cannot remove a nonzero proper kernel. This is why knowing that a cyclic-board read commutes with coefficientwise Frobenius does not license quotienting by a Singer-invariant submodule. The example is a model packet and named read, not a claim about the auxiliary's actual chosen coefficients or an integral pivot.
