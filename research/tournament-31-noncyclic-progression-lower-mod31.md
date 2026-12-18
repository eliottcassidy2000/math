# Any noncyclic extension of the named 23-sheet bank needs at least five progressions

A 24th **cyclic** Steiner sheet is impossible. A noncyclic sheet in the named 930-triangle remainder is still not ruled out, but it must contain **at least five arithmetic-progression triangles**. The full orbit-count relaxation has minimum exactly five. There are two independent congruences: the three doubling clocks force the number of progressions to be 2 mod 3, while a quadratic residue charge mod 31 rules out exactly two.

## Pass from physical triangles to orbit inventories

If a Steiner sheet uses c_T triangles from orbit T (not necessarily 0 or 31), then for each pair-distance d the total of c_T times the multiplicity of d in T is 31. There are 31 physical pairs of each undirected distance. This necessary condition does not assume the sheet respects the cyclic symmetry.

In the [named remainder's three-clock chart](./tournament-31-residual-parity-triple-clock-obstruction.md), the legal types are XXY, YYZ, ZZX. A progression has both its repeated distance and its doubled distance in the same clock. Let x,y,z count the legal triangles of the three types, and let p_X,p_Y,p_Z count progressions in each clock. The aggregate equations are

    2x+z+3p_X=155,   x+2y+3p_Y=155,   y+2z+3p_Z=155.

Taking four times the first plus the second minus twice the third gives 9x=465−3(4p_X+p_Y−2p_Z). Hence p_X+p_Y+p_Z≡2 mod 3.

## A mod-31 charge excludes the two-progression case

On distances 1 through 15 take

    u = (1,4,14,16,5,25,28,2,10,20,18,7,9,19,8).

Equivalently on the doubling classes rooted at 1,3,5, the charge starts at 1,14,5 and multiplies by 4 at each doubling. It is a permutation of the nonzero squares modulo 31. Every residual legal signature has charge zero, as verified by the following short list:

    1,9,10 ; 1,7,8 ; 1,3,4 ; 2,14,15 ; 2,11,13 ; 2,6,8 ; 3,9,12 ; 3,7,10 ; 4,12,15 ; 4,5,9 ; 5,12,14 ; 5,11,15 ; 6,11,14 ; 6,7,13 ; 8,10,13.

A progression with repeated distance d has charge 2u(d)+u(2d)=6u(d), always a nonsquare since 6 is a nonsquare mod 31. The total charge of any Steiner sheet is zero modulo 31 by the physical inventory of 31 pairs per distance. But two nonsquares cannot add to zero: multiplication by −1 swaps nonzero squares and nonsquares at 31. Since 2 was the only smaller nonnegative count allowed by the clock congruence, at least five progressions are forced. This is a constraint on actual triangles, not merely on a signed orbit cover.

## Exactness only for the orbit-count relaxation

Here is a feasible orbit inventory at the lower bound. A row (c,x,y) means use c triangles from the orbit of {0,x,y}, without asserting they can be chosen pair-disjoint. In each admissible orbit the inventory is ≤31, and in each progression orbit it is ≤15 (two pairs per repeated distance). The counts sum to 155, use five progression triangles, and give exactly 31 for each distance.

```text
1 1 16
10 1 22
10 1 24
10 1 28
1 2 4
10 2 17
9 2 20
10 2 25
1 3 6
9 3 22
10 3 24
10 4 19
10 4 26
12 5 19
9 5 20
9 6 20
11 6 24
11 8 21
2 9 20
```

The two congruences use distinct pieces of the same doubling geometry: the 3-adic clock sums distinguish the *quantity* of progression repairs, and the mod-31 square charge distinguishes which kinds of sums can vanish. A noncyclic Steiner completion remains open here; the displayed inventory is not a placement certificate.
