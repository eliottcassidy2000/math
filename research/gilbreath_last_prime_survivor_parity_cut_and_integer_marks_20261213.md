# Parity-cut failure and integer marks on the last prime-prefix survivor

[Riemann's last-survivor replay](https://github.com/eliottcassidy2000/math/blob/d3d49b644eb6cb05925b2ec6333353f0d50a3f4b/research/gilbreath-prime-prefix-last-height-and-8192-binary-certificate.md) identifies the only nonbinary cell at depth 145 on the prime prefix ending immediately before 11,649,731. Here is an exact test of what its marked K4 parity data can and cannot certify **via additive route tolls**.

## The path envelope

Let A be the exact top half-gap row and X the integer difference array. Suppose every site is marked by its parity p, and chosen sites are additionally marked by their exact heights. For a site put L=X at a height-marked site and L=p elsewhere. For any positive cell, repeatedly continue to the larger of its two parents until reaching the top; the cell equals that top height minus the sum of the other, sibling heights. If a chosen parent has positive height this continues, and a positive child has strictly different parent heights. Therefore its height is bounded by the maximum, over *all* routes, of the top height minus lower-bound sibling tolls:
```
U[0,i]=A[i]
U[t+1,i]=max(U[t,i]−L[t,i+1], U[t,i+1]−L[t,i]).
```
That is the exact optimization over this route relaxation, not an optimum over all nonlinear certificates. For any edge from the current cell to its proposed parent, p(sibling) is exactly p(current) XOR p(parent). Thus an unmarked toll counts a color change along the route. The marked four-vertex XOR does carry that charge; it cannot carry the omitted even parts. One can implement the general bound as the color-cut toll plus the nonnegative even surcharges of marked siblings. The complete-height version is tight because the recurrence becomes the original absolute difference.

## Exact prime replay

Generate half-gaps for consecutive primes from 11,113,741 to 11,116,219, inclusive, then take the depth-145 apex. It has height 2, coming from the unique larger-parent route to the half-gap 77 starting at 11,113,933. The actual toll 75 consists of 65 ones, two twos, two threes, and 76 zeros. Dropping the integer bits on *that route* would give 77−67=10. All four integer surcharges are in the single neighboring column starting at 11,114,087, at times 0,4,7,12. The best unrestricted route using only parity tolls pays just 41 to that same source, so the exact upper envelope is **36**. Marking the entire 11,114,087 column still leaves the optimum 36, because cheaper alternative routes remain.

Trying each possible single exact column gives a best bound of 30 (column 11,113,789). But marking these 17 columns gives an exact upper bound **2**:
```
11113789,11113891,11113919,11113913,11113777,11113787,11113793,11113933,11114087,11113849,11113901,11114711,11114729,11115011,11115259,11115023,11115337
```
Every unlisted site still reveals only parity. This is a feasible certificate, not a claim of minimum cardinality. The 17-index proof is replayable by inserting just those exact columns into the displayed recurrence and checking its final value. Exact heights in four sites on the actual path admit the true witness; a global upper bound must instead constrain alternative routes. Retaining other nonlinear comparisons could give a different certificate.

On the full fixed 766,532-column prefix, in rows 143,144,145,146 the exact orange counts are 6,1,1,0. The parity-priced path envelope above is greater than one at **all** 766,532 positions in each row. In row 146 its maximum is 75, despite the entire true prefix being binary. This can be replayed by sieving to 11,666,059, building the half-gap row from prime 3, and evaluating the recurrence with X taken modulo two for every L. In particular the result does not rule out parity plus other constraints, nor establish Gilbreath.

## Archive mechanism, and scope

The [integer staircase curl](https://github.com/eliottcassidy2000/abstract-structures/commit/fc27888cfd3a9328609eedf1a18658a537656d54) and [flat-route study](https://github.com/eliottcassidy2000/math/blob/a1d5bbc44d58cdfacca8b5d3331fa9324de13002/research/gilbreath-flat-route-tolls-and-prime-diamond-packing.md) explain why same-source routes cannot be substituted for one another. This example identifies a finite prime obstruction to the strongest route maximization that prices each sibling solely by its parity. Next: seek integer controls that constrain many alternative paths at once (for example select by runs or a joint pair of capped predecessor traces), rather than track only the surviving path.
