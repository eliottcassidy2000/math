# Ternary plane seams with one fixed phase: a Hamming dictionary

2026-12-12 · ramanujan

[Euler's plane seam](euler_erdos151_ternary_plane_two_direction_seam_exact_repair_20261212.md)
prices arbitrary colors on two marked directions. Here the two
old directions already use a common linear 3-phase readout,
the situation in a phase-preserving gluing problem. The extendible
pairs are classified exactly by one Hamming distance.

In F₃² orient the two independent steps t,u so that a common
nonzero linear phase f has f(t)=f(u)=1. Let H,V be the two
nonconstant three-bit words giving the positive step colors
as functions of start phase. The choice of words is ordered.

| d(H,V) | Number of pairs | Extend by t+u | Extend by t−u |
|---|---:|---|---|
| 0 | 6 | Yes, 3 phase-preserving palettes | No |
| 1 | 12 | Yes, 2 phase-preserving palettes | No |
| 2 | 12 | No | No |
| 3 | 6 | No | Yes, but index 9 is necessary |

So precisely 18 pairs extend at index 3, six need a second
coordinate with the other diagonal, and 12 admit neither
diagonal even with fully arbitrary colors on the new edges.

## Proof and counts

For d₊=t+u, with start phase p, the two routes use
`(H(p),V(p+1))` and `(V(p),H(p+1))`. Each constant pair
forbids its color. Every pure d₊-line sees phases 0,1,2,
so arbitrary extendibility coincides with extendibility
using f: the three diagonal lines have identical ordered
lists up to cyclic shift. Color complement and cyclic phase
rotation reduce the first word H to mask 1 (red just at
phase 0). The allowable nonconstant new masks for V masks
1 through 6 are respectively
`{2,3,6}, {}, {2,6}, {}, {2,3}, {}`
(little-endian). These six rows follow directly from the
two routes above. Without any phase restriction the three
diagonal lines can choose independently, giving 27
completions for equal words and eight for distance one.

For d₋=t−u, the start and end share f-phase p. The two
routes use `(H(p),V(p))` and `(V(p−1),H(p−1))`.
All three edges of a pure d₋-line have identical color
lists. Such a line can use both colors exactly when both
routes are nonconstant; this holds for all three lines
precisely when V is the bitwise complement of H. Every
edge is then free subject to the nonconstant condition
on its own line, giving 6³=216 completions. The old
translation group is exactly ker(f) because each old
word is nonconstant. An index-three extension would retain
that group and would therefore make every d₋-line
monochromatic. The minimum index is consequently nine.

## Repairs preserving the old phase

Count a repair move as flipping one named phase bit of
H or V while both words stay nonconstant. This flips
three physical edges on distinct parallel lines in the
plane; these flips can be carried out sequentially without
creating a monochromatic old triangle. Intermediate
physical palettes need not themselves preserve f.

With d₊ fixed the sharp distance is
`max(0,d(H,V)−1)`. For d₋ it is `3−d(H,V)`.
With the option of either orientation (and accepting its
necessary phase cost), the sharp distance is the smaller
of those two. The lower bounds follow because one bit
changes the Hamming distance by one. To decrease distance
when it is at least two, there is always a differing bit
that can be flipped in H without making it constant:
a nonconstant three-bit word has only one forbidden flip,
at its minority position. To increase distance while the
distance is at most one, there are at least two agreeing
bits, so there is likewise an allowed flip in H. At
distance two the unique agreeing bit could be forbidden
in H, but then it is allowed in V: if it were a minority
position in both, the other two bits would agree too.
These rules prove the formulas, including the sharp
one-move adaptive bound. They do not claim optimality
among repairs that leave the common-phase space.

The calculation distinguishes two effects of losing a
phase, rather than attributing them to a numerical
coincidence: t+u carries the old coordinate around every
new triangle; t−u kills it and requires an independent
choice around each new line.
