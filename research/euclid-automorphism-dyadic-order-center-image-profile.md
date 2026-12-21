# Exact center-image profile for potentially doubled dyadic orders

[Cauchy's seven-step cutoff](https://github.com/eliottcassidy2000/math/blob/46b6365b594906820bb532f187d948aefe5bdade/research/cauchy-tower-marked-seam-and-high-order-obstruction-vanish.md) uses only dim Z. A sharper test for a specified diagonal pair involves the *actual images* of its center nilpotent, not its largest possible rank. The resulting bound is exact in the linear marked model with those diagonals. It is only a screen for the actual tower, where additional compatibility may prevent realizing some possibilities.

Let q≥4 be dyadic. Work on the preimage of the fixed bank B with center Z, and write D=R−I on B, N=d_Z−I on Z, N_W=N|W on the fixed plane preserved by d_Z. They satisfy D^q=N^q=0. In a section,
```
d−I = [ N  F ; 0  D ].
```
Consider a Jordan block of B of length l and a top basis vector b, so D^(l−1)b is its bottom. As F varies, the possible values of d^q−I at b are exactly im N^(q−l):
```
h(b) = Σ_(i=0)^(l−1) N^(q−1−i) F(D^i b).
```
The terms lie in that image, and the bottom input alone realizes every value in it. Requiring h to land in W just intersects with W, because all other values on the block are N^i h(b) and W is invariant. The norm corrections from Hom(B,W) are exactly im(N_W^(q−l)) on that block, by the identical formula with F valued in W. Thus the exact space of *potential* order obstructions on an unmarked block is
```
(W ∩ im N^(q−l)) / im(N_W^(q−l)).
```
This replaces the universal q−7 cutoff by the exact image-depth test for the diagonal center action.

## The named X vector improves one block's test

Choose a Jordan basis whose bottom in one block is the fixed vector x (choose the block of least length among its nonzero bottom components, then add the matching deeper vectors of the longer blocks to its chain). Take the section at x to be the named lift, so the actual normalizer constraint is F(x)∈W. On this one block of length l≥2, the potential space sharpens to
```
[ W ∩ (im N^(q−l+1) + im N_W^(q−l)) ] / im N_W^(q−l).
```
Indeed the i=l−1 term now has its input in W, and the i=l−2 term realizes the entire deeper center image; earlier terms add nothing. If l=1, delete the deeper term; the quotient is zero. All correction maps used in the denominator still respect the seam. This shows an extra center-depth step of protection on the block containing x, even if x is the bottom of a long Jordan chain rather than a separate singleton.

For example, with a nonsheared W and q=8, a bank block of length six can obstruct only through W∩im N²; if it carries the named seam it requires W∩im N³ instead. If these candidate quotients all vanish, any liftable middle element with the given diagonals admits an order-q lift. If additionally the displayed numerators all vanish, every lift already has order q. Nonzero spaces here give possible marked linear obstructions, not existence of order doubling in the actual tower.
