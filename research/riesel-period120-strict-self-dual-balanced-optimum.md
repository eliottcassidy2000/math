# Period 120 strict reciprocal wheel: total and balanced optima coincide

[Shannon's sharp period-120 result](https://github.com/eliottcassidy2000/math/blob/adb599e5624a65d80a92bf122587372565aa5661/research/shannon-riesel-period120-strict-self-dual-sharp-29-holes.md) bounds total signed coverage by 211/240. It attains 109 and 102 on the two sheets. This leaves the stronger balanced objective: maximize the smaller of the two coverages. The total bound forces the smaller to be at most floor(211/2)=105.

Here is an exact construction attaining **(106,105)**, hence closing the balanced optimum at the same total. No randomized search or unverified computation is needed. Use the CRT coordinates (dyadic row mod 8, odd column mod 15) and call the first sheet plus. On the plus sheet, the pure order-two guard covers even rows and the order-four guard covers rows 1,5. Put the order-eight guard on minus row 0 (plus phase 4). As in Shannon's sharp construction, the two order-2q-type guards fill both signs in the four columns C={0,5,10,14}.

The remaining unfilled columns then have the following disjoint allocations:
- Plus: order-12 guard 13 takes odd rows 3,7 in the mod-3 column 0 class. Four of those columns are outside C, contributing 8 cells.
- Minus: order-20 guard 41 takes even rows 2,6 in the mod-5 column 1 class (6 cells); order-24 guard 241 takes row 4 in mod-3 class 1 (4 cells outside C); order-40 guard 61681 takes row 2 in mod-5 class 2 (3 cells).
- The two order-60 guards take rows 2,6 in singleton columns 3 and 8 (4 cells), and order-120 takes row 4 in column 9 (one cell).

All these additional cells are distinct and outside the already filled portions. The totals are
[
C_+=60+2·11+4·4+8=106,\quad
C_-=60+1·11+4·4+6+4+3+4+1=105.
]
This moves the actual dyadic seam between the two sheets rather than trying to balance only a scalar sum.

```js
const P=[3,5,17,11,331,13,41,241,61681,61,1321,4562284561],
 D=[2,4,8,10,30,12,20,24,40,60,60,120],
 plus=[0,1,4,5,29,3,16,16,22,48,8,24];
const minus=plus.map((r,i)=>(r+D[i]/2)%D[i]);
const C=r=>Array.from({length:120},(_,e)=>e).filter(e=>D.some((d,i)=>e%d===r[i])).length;
if(C(plus)!==106||C(minus)!==105)throw Error("balanced");
```

This is the strict even-guard model; it does not address the broader odd-guard sign-specific case or Riesel/Brier minimality. Its constructive mechanism uses the marked CRT 3×5 column grid, the four-way-junction idea of aligning an exact boundary row, and the distinction between a sum optimum and a common balance budget in the reciprocal-wheel project.
