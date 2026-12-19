# Exact mod-two peak-budget test and a sharp weighted one-parity lane

[Euler](https://github.com/eliottcassidy2000/math/blob/9306ca454276592fceb4977d598cbf8413b6754a/research/euler-gilbreath-peak-budget-four-lines.md) proved the minimum retag cost is the strict-peak count with four lines. Here are an exact three-color decision reduction (without enumerating choices of inheritance cuts), a weighted all-prime family, and a certificate on actual consecutive primes.

## A planar mod-two reduction

Keep every singleton winner edge between a positive parent and its only positive child, and contract these paths. Do not keep either winner edge from a peak with two children. Use horizontal inequalities between adjacent positive cells in the rows being compared. The two children L,R of a peak must differ. Peak-optimality requires the parent's mark P to equal either L or R, so exactly one child retags. Terminal children whose row is not compared can inherit freely and are omitted from the graph.

* With **two lines** the disjunction is automatic: distinct children use both colors. Thus peak-optimality is exactly bipartiteness of the singleton-contraction graph.
* With **three lines** put one new vertex A in the triangle of each peak with edges to P,L,R. With L≠R, A must take the third color. The edge A–P forbids P from using that color, so the disjunction is encoded exactly. Thus peak-optimality over F₂ is equivalent to three-colorability of this **single** planar augmentation. The original triangular mesh supplies the embedding: place A inside the triangle and delete its two original winner sides before adding the edges. Contract only singleton winner edges. A regular greedy keep-all-left or keep-all-right policy is not equivalent to coloring this object.

For example, the tape (3,0,1,3,0,3,1,0,3) defeats both uniform keep-left and uniform keep-right policies over three colors, but a mixed choice works. This shows why selecting a branch independently of the later comparisons needs proof. This reduction does not prove the augmented graph always three-colorable.

## Exact weighted theorem on one parity

On the whole integer line take any finitely supported nonnegative initial row supported on one parity, with values allowed to vary. Every even row is supported on one parity. Its entries each appear twice as adjacent copies in the next row; the internal edge of each pair is zero on the following row, returning the support to one parity. The odd rows themselves have no strict peaks, because each positive site has an equal twin.

Two integral coordinate lines attain Euler's lower peak bound *simultaneously at every prime*. In each positive run of an odd row assign the two colors alternately. Every positive pair then receives opposite colors, so exactly one child inherits and one child retags, no matter which line the parent carried. At an even row propagate each nonzero winner's mark at no cost; its positive sites are not adjacent. On a terminal odd row with no subsequent comparison inherit both lines without charge. Therefore the count through T is the sum of support sizes on the compared even rows t≤T−2. The argument does not use equality between the nonzero seed weights or Rule 90 linearity. Zero padding is part of this full-line model.

## The full actual nine-step witness needs three lines, not four

The [actual prime block](./gilbreath-nine-unpaid-prime-steps-and-zsigmondy-innovation.md) gives the half-gap row
```
21 8 7 3 2 1 2 1 5 1 8 1 5 4 5
```
Through its whole difference triangle, there are 13 strict peak retags. These are achievable with the three integral lines (1,0),(0,1),(1,1) and thus also in characteristic two. A row-by-row certificate below uses the characters 0,1,2 to label those three lines and "-" for zero height; the last singleton inherits and is omitted:
```
021201010101012
02120101010102
012---1-1-01-
0-2--01010-1
021-0----01
0-102---0-
01--2--02
01-02-0-
-10-202
1-02--
10-2-
-012
0--
0-
```
To replay, for each row compare adjacent positive characters for inequality, then compute adjacent absolute differences; for every positive output count one retag exactly when its character differs from the larger parent's. The total is 13. For a lower bound on the palette, in row-major numbering from zero the singleton edges
```
54→65→75→84,     56→67→76→85
```
are necessarily contracted at the peak budget. The physical comparisons (54,55), (55,56), (84,85) then make a triangle of mutually different colors, so no two-line peak-optimal solution exists.

The [first-loop/Rule 90 cut](./plane-flag-first-loop-and-rule90-rigidity.md) explains exactly when the first paid split is forced, the [full filtration compiler](./plane-flag-gilbreath-compiler-and-conflict-graph.md) keeps the same winner names through both real and residue comparisons, and the [ghost matching lattice](./gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md) provides a separate example of a residue obstruction invisible at odd primes.
