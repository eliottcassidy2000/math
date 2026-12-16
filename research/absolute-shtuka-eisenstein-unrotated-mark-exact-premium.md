# An unrotated Eisenstein mark can cost 7/3 of the optimal matrix height

This distinguishes the [freely rotated common mark](https://github.com/eliottcassidy2000/absolute-shtuka/blob/98762b4b1da0534172531444b68c454bbc04a969/sources/three-point-eisenstein-four-bases-common-mark.md) from a literal generator transported unchanged through the precision tower. Write the sector representative of an Eisenstein ideal generator as Δ=A+Dω with 0≤D<A, N=A²−AD+D². The lattice map is a+bω ↦ (b,a−2b), and H is its unpinned optimal basis height.

**Exact pinned heights for all unit lifts.** Up to sign, the three marks have heights
```
pinned Δ:         H
pinned (1+ω)Δ:   A+D
pinned ωΔ:       2A−D.
```
The first is the four-basis theorem. The other two require no search: the marked column itself has the claimed max norm, and Δ is a basis partner whose height is at most A. Thus no other partner can improve either. In particular the increase comes entirely from the specified vector, not from an inability to complete it.

**Sharp penalties.** Over the whole sector the largest ratio to H for ωΔ is 2, at D=0. For (1+ω)Δ the largest ratio is 7/3 at D/A=3/4. These follow by taking the ratio to the seven positive affine pieces of H: on each segment such a ratio is monotone or constant, so only endpoints matter. The two ratios at the breakpoints t=0,1/2,6/11,5/9,5/8,2/3,3/4,1 are:
```
(1+ω): 1, 1, 17/13, 14/11, 13/7, 5/3, 7/3, 2
ω:     2, 1, 16/13, 13/11, 11/7, 4/3, 5/3, 1.
```
For the raw generator along the 7/349 rails these are sharp accumulation bounds by density of the angles *modulo π*, not merely modulo π/3. The 7/3 value itself is unattainable there: D/A=3/4 would force N=13(A/4)² with 4|A, while N has no prime divisor 13.

**Exact no-premium phase and lag law.** For a raw generator β=(2−ω)^n(20+3ω)^m, keep its argument mod π, so opposite signs give the same height. The no-premium set is the closed half-circle of length π/2, namely [0,π/2], plus the isolated phase 5π/6. In fact the canonical mark always works on [0,π/3); the (1+ω) mark works exactly for t≤1/2, giving the remaining arc [π/3,π/2]; the ω mark works only at t=1/2, giving 5π/6. Interpreting the phase modulo π, the arc is *half* the circle (angles at boundaries have no effect on limiting frequencies). Thus no premium occurs at half the depths asymptotically along either 7/349 rail or in rectangles with either side growing; the same irrational rotation argument as in [Euler's shell correlations](https://github.com/eliottcassidy2000/absolute-shtuka/blob/04f6662e0051d89630f0b9b7c58ab2577fb15d0c/sources/bombieri-lang-eisenstein-winning-shell-lag-correlations.md) proves this. For any fixed depth lag (a,b), two no-premium phases have exact limiting frequency 1/2−dist(a arg(2−ω)+b arg(20+3ω),πZ)/π. Indeed the overlap length of two half-circles equals π/2 minus their circular displacement. For these positive norm rails the isolated phase is never attained: in the canonical sector it would require t=1/2, hence N=3(A/2)², impossible. The same reasoning excludes the arc endpoints except at trivial depth.

The rational shell test works modulo π/3 because it forgets which unit represents the generator. The present pinned-frame test lives on the threefold cover modulo π; projecting to the smaller phase circle discards exactly which column was retained. This is a bounded and explicit penalty for a literal mark, not a rescue of the pinned affine coefficient or a global shtuka construction.
