# Eight and only eight reflection schedules attain 82 in the 24-cell recipe

After the [nine-shift box wrap](https://github.com/eliottcassidy2000/math/blob/8d36f350484c5e17767c5cac6395e7423ca7e328/research/euler-mondrian-24-cell-nine-wrap-box-construction.md), apply the [three-translation rectangle cut](https://github.com/eliottcassidy2000/math/blob/34d6733d25fa61b0512dcf12aa91851f49ba12f0/research/mondrian-three-translation-rectangle-and-24-cell-82-net-shifts.md) on (1,4), (2,4), (3,4), keeping the placement of the box fixed. At each stage allow independent reflection in either coordinate: four choices per stage, 64 total. **The minimum in this family is 82 distinct shifts.** It is attained by exactly the eight schedules reflecting vertically all three times. Horizontal reflections do not affect any of the eight vertical-pattern counts, because the initial cell and wrap are equivariant under independently flipping the three horizontal axes.

| Vertical reflections in stage order, first stage at low bit | Physical shifts | Feasible orthant-stage cells |
|---:|---:|---:|
| 0 | 90 | 144 |
| 1 | 94 | 150 |
| 2 | 96 | 154 |
| 3 | 92 | 145 |
| 4 | 96 | 154 |
| 5 | 93 | 149 |
| 6 | 94 | 150 |
| 7 | 82 | 130 |

The moves for a vertical reflection are as in the cited construction. For a horizontal reflection evaluate the region inequalities at 1−X rather than X. Thus interchange lower/upper horizontal bounds, replacing each with its complement. Horizontal and vertical reflections commute within one stage. Every actual shift stays distinct within any fixed schedule: each horizontal component of a net move is an integer wrap coordinate plus the signed horizontal recipe shift and a fixed common origin change, so the coefficient of t tells its label (0,−2,+2 up to the specified sign). The remaining integer part fixes the wrap. No vertical inspection is needed for distinctness.

## Exact modifications for replay
In the [82-label replay](https://github.com/eliottcassidy2000/math/blob/34d6733d25fa61b0512dcf12aa91851f49ba12f0/research/mondrian-three-translation-rectangle-and-24-cell-82-net-shifts.md), enclose the entire region loop in a 64-schedule loop. Schedule bits 2i and 2i+1 are respectively the vertical and horizontal reflection of stage i. Make three replacements:

```js
// use this y in place of LS(one,Y) inside stage i:
y = (bits >> (2*i) & 1) ? LS(one,Y) : Y;
// just before applying the horizontal bounds to u_i:
if(bits >> (2*i+1) & 1){
 const tmp=lxs;
 lxs=uxs.map(x=>LS(one,x)); uxs=tmp.map(x=>LS(one,x));
}
// update Y using this dy instead of always sub(beta,r.dy):
dy = (bits >> (2*i) & 1) ? sub(beta,r.dy) : r.dy;
```

The exact root-sign and interval feasibility checks are unchanged. Comparing all 64 results gives the eight winning schedule integers 21,23,29,31,53,55,61,63. Thus the all-reflected strategy is not just one arbitrary successful layout; within these particular stages its vertical choices are forced. This is not a lower bound for arbitrary cuts, box placements, or tetrahedral orientations.
