# Five exact Darby exterior lengths: a coupled cut can still be made Ramsey-homogeneous

2026-12-12. The [four exact lengths theorem](https://github.com/eliottcassidy2000/math/blob/0c39f0c12330612b8a877fd5ef02629beaaca2a1/05-knowledge/results/riemann_erdos592_darby_exact_four_inner_run_lengths_finite_palette_20261212.md) handles all four exterior runs of the second endpoint. This adds the **initial exterior run of the first endpoint**, on the actual ordinal host. A finite palette that reads these five exact lengths, the three interior marked words, and fixed finite-group products across all six exterior runs still produces a monochromatic triangle. The last exterior length and exact interior numeric labels are not part of this statement.

## Normalize the dependence rather than trying to erase it

Write an interior type as (s,t), s<t, meaning E(s,t−s). Fix the same group program, augmented by length modulo L, and use shift labels divisible by L. Let a be the length of the first exterior run of the first endpoint, and (D1,D2,D3,N) the cumulative lengths of the four exterior runs of the second endpoint. Define the five parameters, in order, to be
```
X = a+t+1,     Y1 = D1,     Y2 = D2−s,     Y3 = D3,     Y4 = N.
```
For a fixed type this is an invertible read of the five exact lengths. All five parameters are multiples of L: the first exterior group value is T^(-1), so a is −1 modulo L, and the four exterior run lengths of the second endpoint are 0 modulo L.

Now use a triangle with types AB=(p,r), AC=BC=(q,p), r=p+k. In the abstract seven-batch schedule, A's first exterior run on AC contains exactly k more A letters than it does on AB, because it additionally includes A's first AB flank. Thus the two X parameters of AB and AC are **equal**: the extra k in the length cancels the shift of the upper type label from r to p.

Likewise the initial exterior B run in BC contains exactly the first two B wildcard batches. Its length a_B is the AB cumulative cut D2 minus the B interior itinerary of length 2p+1. Therefore
```
X(BC) = a_B+p+1 = D2(AB)−p = Y2(AB).
```
It is the **same freely chosen parameter** in two roles, not two lengths that need to hit separate shifted copies of an arbitrary sparse set. The total N is still shared by AC and BC.

## Realize the parameters in any common infinite set

In the same ordinal lift, adjust A's first active countdown selector to choose X(AB)=X(AC) from an infinite set H of positive multiples of L. The number of labels before the first interior is affine with slope one in that selector, whose group residue is already specified. The same logic for B's first active selector chooses Y2(AB)=X(BC), after AB's Y1 and before all C batches. The proof for four exact lengths chooses all the remaining Y coordinates in H, allowing Y2 raw cut D2 to be shifted by its fixed type value s. At every choice use a fresh sufficiently large value from H. For each individual edge this produces its five parameters in strictly increasing order: its X has already been chosen before its four Y values, and all its Y values are chosen in the order Y1,Y2,Y3,Y4. The shared C total is assigned only after C1 through C6, so is last for both short edges. The normalizations do not restrict how large any newly chosen countdown may be.

The global order in which independent choices are made is
```
X(AB)=X(AC), Y1(AB), Y2(AB)=X(BC),
Y1(BC), Y2(BC), Y3(BC), Y1(AC), Y2(AC), Y3(AC), Y4(BC)=Y4(AC),
Y3(AB), Y4(AB).
```
The choices on the final B and C batches use a reserved last complete countdown after any surplus top-level blocks. Thus all five parameters on every edge lie in H while respecting the ordinal and group conditions.

Given a finite palette with b colors, apply Ramsey to the five-subsets of positive multiples of L for each of the finitely many shift types on 2^b+1 labels. The type-dependent inverse of the parameters defines the coloring, with arbitrary default values for unachievable observations. On a common homogeneous H the shift graph gives two adjacent types of the same color. The programmed triangle above realizes those colors, and is monochromatic.

The other coupled length is different: the final exterior B run in BC has length N(AB)−D2(AB). Unlike the relation for the initial run, this one involves a difference and the total shared by both short edges. Simply asking all its shifted values to lie in an arbitrary homogeneous H is not justified. The six-length reader, unrestricted palettes, and Erdős #592 remain open here.
