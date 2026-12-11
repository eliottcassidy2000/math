# The first two arithmetic #699 address tiers are rigid

Euler found that the first arithmetic surcharge above the continuum maximum tends to one. There is also a classification of the realizing rows, and the next tier is isolated. For every sufficiently large fixed integer m, the following holds for all sufficiently large n (with j in the half-row). If a budget B produces m+2 addresses and
```
B - sqrt(2 m n) <= 2 - epsilon
```
for any fixed epsilon>0, then the row, column and budget must be one of the following two families with q tending to infinity:
```
s=2 or 3:
  B=2 m q+s,    n=q(2 m q+s),    j=2 m q+s-2.
```
Conversely these have m+2 directions at that budget. Their surcharges approach 1 and 3/2 respectively, strictly from above. In particular every sufficiently large actual row needs **strictly more than** continuum budget plus one, though this lower bound is the sharp infimum limit. This is about addresses and not prime supply.

## Strip rigidity and the half-integer loss

Replace the budget by its integer floor (address costs are integers). In the unscaled square the half-side is B/2, and the determinant of the row lattice is n. By the large-budget near-max rigidity, for m sufficiently large and n sufficiently large depending on m, a lattice meeting this count at B=sqrt(2mn)+O(1) has just one nonzero transverse row; its short vector is near an axis. This follows uniformly for all large m from the normalized row estimate: any violating sequence with m->infinity would have its normalized count tending to 2 and hence t->1, kappa->0, which permits only one row. In particular its dominant step A satisfies mA>B/2.

Write the short vector in unscaled square coordinates with magnitudes A>=C>=0. Both A and C are half-integers. The extreme m+1 row points span m steps along the short vector, so mA<=B. Centering the ends shows
```
n <= (B/2)(A+C)-mAC.
```
Set D=2B-2mA>=0 and b=2C. Equivalently
```
2 m n <= B² - B D/2 - m b(B-D)/2.
```
Since D/B is bounded strictly below one by the near-axis geometry and B-sqrt(2mn)=O(1), the first term forces D=O(1) and the second then forces b=O(1). Dividing the displayed loss by B+sqrt(2mn) gives asymptotic surcharge at least (D+m b)/4+o(1). A nonzero transverse step b>=1 cannot occur below surcharge 2 if m>8. This exposes the arithmetic half-integer obstruction before analyzing the endpoint shear.

## Exact endpoint congruences on the axis

An axial short vector comes from a reduced address (q,h) with q>0 and u=nh-qj equal to +2q (horizontal) or -2q (vertical). Thus n=qK with K an integer, the lattice step is 2q, and j=Kh∓2. Let (q',h') be a primitive companion with qh'-hq'=1. Its nonzero row coordinate has height K/2, and its along-row shift is K/2+2q' in the horizontal case or K/2-2q' in the vertical case. Put B=2mq+s and K=2mq+c with integers s>=0 and c<=s (the row height bound). To fit m+1 row points the leftmost point must lie within s/2 of the nominal extreme, which is equivalent to
```
|4z+c|<=s,     z congruent to +q' (horizontal) or -q' (vertical) mod q.
```
Here z is a nonzero integer since q' is a unit modulo q and q tends to infinity. Conversely these height and endpoint conditions suffice to fit the whole row. The surcharge is s-c/2+o(1). Below 2-epsilon we have s<=3 because c<=s. For s=0,1 the finite inequalities force z=0 or leave surcharge at least 2. For s=2 or 3 they leave exactly c=s and z=-1: with s=2 only c=1,2 can be below 2, and with s=3 only c=3; check |4z+c|<=s directly. In the horizontal case q'=-1 modulo q implies h=1 modulo q, hence h=1 in the half-row. In the vertical case q'=1 modulo q implies h=-1 modulo q, outside the half-row when q>2. This yields exactly the stated families, with q'=-1,h'=0 as a valid horizontal companion.

Finally in each family sqrt(2mn)=sqrt((2mq)^2+2mqs)<2mq+s/2, so the surcharge is strictly larger than s/2. The width and height conditions give all m+1 transverse primitive points plus the short direction. For large q the exact continuum maximum is also m+2 at the resulting budget, by the all-budget bound. A noninteger reported B below the bound can have the same addresses only if its integer floor is the displayed budget; the classification concerns the minimal integer budget.

Archive prompts: AMM 12592's half-integer obstruction (fdb7df09), primitive compact covering at the 1/13 boundary (a71c9846), and the strict integer rounding wall (59867cf8). They suggested first ruling out a half-integer transverse direction, then recovering the unique companion residue on the surviving axis.
