# Exact seam genus and all optimal rotations on sheared Rule 30 covers

Euler's contracted one-column bound and alternating phases solve the rectangular repair problem. They also give the **exact minimum on every finite sheared cover within the lifted-seam repair class**, including arbitrary rotations on each lifted seam vertex, not just a periodic lift of one repair. The number of optimal repairs is exactly 4^(d/r), even when r=1; the short orbit needs a small separate equality argument.

Let the base spacetime board be odd w≥5 by 4, and let u,v denote its spatial and temporal lattice vectors. Let L⊂Z⟨u,v⟩ be a subgroup of index d and let r be the order of v in the quotient group. Pull up the ordinary checkerboard rotations outside the preimage of the base seam column, and allow independent arbitrary cyclic rotations at every lifted seam vertex. Then
\[
 \boxed{\ g_{\min}=1+wd+d-d/r,\qquad
 \#\{\hbox{optimal labelled seam rotations}\}=4^{d/r}. \ }
\]
For L=⟨du,v−su⟩ this is 1+wd+d−gcd(d,s), counted among all repairs of the lifted seam, not merely the translational ones.

## Decoupled seam clocks

Each seam component after contracting fixed outside paths is one time ring of length h=4r. Indeed moving four time units changes the quotient class by v, so its orbits are d/r cycles of size r. The contracted excursions have spatial radius less than w and return to the same seam line in the universal cover. The local table entries (length, time increment, reversed incoming label) for outgoing labels 0 through 5 are
\[
\begin{array}{c|rrrrrr}
\mathrm{even}&(1,1,3)&(2,2,5)&(2,2,4)&(1,-1,0)&(4,0,2)&(4,0,1)\\
\mathrm{odd}&(1,1,3)&(4,0,5)&(4,0,4)&(1,-1,0)&(2,-2,2)&(2,-2,1).
\end{array}
\]
This follows by tracing through the unchanged checkerboard rows and is the same segmented table as Euler's rectangular proof. Thus the different rings cannot interact through a face. All outside-only faces are the ordinary nonwinding squares from [Gauss's base patch](https://github.com/eliottcassidy2000/math/blob/9ba104b4dd3e71adc17fcf74a84d54ff927926eb/05-knowledge/results/gauss_rule30_odd_wrap_two_winding_seam_20261211.md); they are independent of repaired rotations.

## Local optimum and the h=4 equality case

There are 2h long loops of length 4, giving at most 2h faces containing a long loop. For the other faces, let m be the number that mix a short with a vertical. Each needs at least two verticals by parity and one short. A short-only face uses at least h/2 shorts, because it follows one time parity in a fixed direction. A vertical-only face uses at least h verticals, because reversing immediately would fix an input of the cyclic successor. The upper bound for non-loop faces is therefore
\[
 m+2(2h-m)/h+(2h-2m)/h=m+6-4m/h\le h+2.
\]
For h>4 equality forces m=h; every loop is separate, each mixed face uses one short and two verticals, and the remaining short-only faces are the two parity windings.

For h=4 the last inequality is constant, so m needs an extra argument. Equality forces m even, since (8−2m)/4 must be integral and all face bounds are attained. If m=0, the two vertical directions continue unchanged at each row and their two labels form a closed two-cycle of the seam successor, impossible in a cyclic rotation of degree six. If m=2, the remaining pure vertical winding uses all verticals of one orientation. Both mixed faces must therefore compensate their short increment using verticals of the other orientation, so their short origins have the same parity. At a row of the opposite parity, both vertical directions continue unchanged: one is in the pure winding and the other is at the midpoint of a mixed face. This again makes the closed two-cycle. Thus m=4, giving exactly the same equality pattern as taller rings.

## The four phases and global count

In that equality pattern let the bit at row t select which of its two short exits belongs to its pure winding. This choice determines the whole face routing together with the preceding bit of its parity (t−2 at even t and t+2 at odd t). The mixed short returns to its origin by two vertical darts; the two long loops close at their own row. To check rotation validity, use the table above: at each row the local successor is a 6-cycle precisely when the two indicated bits differ (if equal its cycles have lengths 4 and 2). There are therefore two alternating bit phases on each of the two parity cycles, giving exactly four labelled optimum rotations on that ring. This proves necessity as well as sufficiency. The h=4 phase classification did not assume that every optimal rotation was a lift of the pictured patch.

The contracted segments cover 14h original darts on each ring, so all outside-only face counts are (6·4wd−14·4d)/4=6wd−14d. Add 3h+2 faces per ring, obtaining 6wd−2d+2d/r. Euler's formula with 4wd vertices and 12wd edges gives the asserted genus. The independent choices multiply to 4^(d/r).

The statement gives optimality and rigidity only relative to the indicated fixed outside rotations. It does not settle unrestricted minimum genus on sheared covers.
