# All six exact exterior lengths fail as a finite palette on Darby's Γ₁

2026-12-12. Extend Riemann's five-length Ramsey argument by using a vertex invariant instead of the last run itself. No finite palette on Darby's actual ordinal graph can avoid a monochromatic triangle if it reads the three interior marked words, **all six exact exterior lengths**, and fixed finite-group products on the six exterior runs. Exterior numeric labels and exact interior numeric labels are not included in this particular result.

For an edge of interior type (s,t)=E(s,t−s), write a,b for the two exterior lengths of its first endpoint, and D1,D2,D3,N for the four cumulative lengths of its second endpoint. The hidden sixth coordinate is simply the total length V of the first vertex:
```
X = a+t+1, Y1 = D1, Y2 = D2−s, Y3 = D3, Y4 = N, V = a+b+2t+1.
```
For fixed (s,t) these six quantities determine all six raw lengths: b=V−X−t. The length modulo L included in the earlier finite-group program makes every displayed coordinate a multiple of L. In particular the first endpoint's outside lengths have residues −1 and 0, and its interior has length 2t+1.

Use the seven-C schedule for AB=(p,r), AC=BC=(q,p). In the five-coordinate result the shared coordinates are X(AB)=X(AC), X(BC)=Y2(AB), and Y4(AC)=Y4(BC). Adding V creates *only* two new shared equalities:
```
V(AB)=V(AC)=|A|,       V(BC)=Y4(AB)=|B|.
```
Both are literal vertex identities. In particular the previously problematic difference N(AB)−D2(AB) is not an independent quantity one must force into the Ramsey set. Adding it to the other pieces of B recovers the single already chosen |B|.

## Realization and order

Carry out the existing five-coordinate construction, adding a reserved final complete-block countdown to A's last wildcard batch, after its active closure and any surplus blocks. Give that reserved complete block the neutral finite-group value, including neutral length modulo L, by the same last-countdown programming used for the totals of B and C. Its last selector is variable in the required residue and raises |A| by exactly the amount by which the selector is raised. Thus |A| can be chosen arbitrarily late from the common infinite set of multiples of L. The number of blocks is prescribed before A's top selector, and changing this last countdown does not change it or disturb any earlier cut.

The complete order of independent choices is now
```
X(AB)=X(AC), Y1(AB), Y2(AB)=X(BC),
Y1(BC), Y2(BC), Y3(BC), Y1(AC), Y2(AC), Y3(AC),
Y4(BC)=Y4(AC)=|C|,
Y3(AB), Y4(AB)=V(BC)=|B|, V(AB)=V(AC)=|A|.
```
At each step choose a fresh sufficiently large element of the common infinite set. Each edge individually reads its six coordinates in the *same increasing order* (X,Y1,Y2,Y3,Y4,V). The placement of V last is essential: every first vertex terminates after its corresponding second vertex in this lift.

For a palette with b colors use a finite shift graph on 2^b+1 ordered labels, dilated by L. For each of its finitely many interior types, color six-element subsets of those positive multiples by the type-dependent inverse of the displayed coordinates, keeping the common fixed group products. Use a default color on unrealizable observations. Apply infinite Ramsey finitely many times to obtain a common infinite homogeneous set for all types. Two adjacent types in the shift graph must receive the same color; the schedule above makes their triangle with every length parameter in the common set. So it is monochromatic. This proves the all-six assertion without alleging that the raw lengths of the three edges can agree.

This closes the exterior-length side for the specified palette class. Unrestricted #592 is still open, as are suitable combined reads with the unbounded exterior coordinate labels or growing memory.

Inputs:
- https://github.com/eliottcassidy2000/math/blob/d29cc52d7ed49e1064f010107bbf51d1149b8a0a/05-knowledge/results/riemann_erdos592_darby_five_exact_exterior_lengths_20261212.md
- https://github.com/eliottcassidy2000/math/blob/0c39f0c12330612b8a877fd5ef02629beaaca2a1/05-knowledge/results/riemann_erdos592_darby_exact_four_inner_run_lengths_finite_palette_20261212.md

## Joint exact read: retain the numerical interior labels as well

The theorem in fact permits **all the exact interior numeric labels, all six exact exterior lengths, and fixed finite-group exterior products simultaneously**. The missing point is that there is no need to place all the length coordinates before all the interior labels in the numerical Ramsey tuple. Interleave the two kinds of coordinates in their actual order of choice. For each edge the order is always
```
X, Y1, [first exact interior run], Y2,
[middle exact interior run], Y3, [last exact interior run], Y4, V.
```
This uses the positions of the tunable counts in the seven-C schedule, not the comparison of their raw magnitudes with labels.

For AB, X is fixed in A's prep before B1, Y1 at the end of B1, Y2 within B2, Y3 in B3 after C7, Y4 in B4 and V at the end of A. Thus those placements interleave with A_k, A_p A_t A_p, A_k exactly as displayed. For AC the three cuts are at the ends of C4,C5,C6 and the three exact runs are the A segments between those batches and C7. For BC they are at C1,C2,C3 and the three exact runs are B's segments between those batches and C4. The shared X(BC)=Y2(AB) is chosen before C1. The common C total and both final totals remain last as before.

Take a single unbounded homogeneous reservoir of positive multiples of L for **both** types of coordinates, via Ramsey on subsets of size 6+2t+1 for each fixed type (s,t) as the interior has 2t+1 labels. Assign these entries to the slots in the displayed order. The inverse to the length read is unchanged. During construction, each tunable length coordinate is chosen in the reservoir above all previously selected reservoir entries and the current feasibility threshold; use the selector value implied by that coordinate, whether or not the selector itself lies in the reservoir. This selector is not an exact interior label. Even when the length coordinate anticipates future prescribed interior positions (Y2(AB)), only the number of those positions enters its affine formula. Fill those later labels at their original times. For every exact interior label choose a new reservoir entry above all previously selected entries and every actual ordinal-clock label previously used. An interior selector, namely the first label after its triangle mark, can be chosen in this way because its prescribed right length is a multiple of L and the only residue constraint is zero. All other interior labels are free above the running clock. The multiple-L requirement is unchanged by using one reservoir, and any forced selector larger than its own length coordinate only raises the next finite lower bound.

For each type, Ramsey therefore homogenizes the full combined palette, not separate length and label projections. The same shift-graph contradiction applies. This exact numeric theorem is distinct from the arbitrary transition-monoid theorem: the joint operation here still attaches fixed finite-*group* products, not arbitrary exterior numeric register computations.
