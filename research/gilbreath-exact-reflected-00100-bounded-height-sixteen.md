# A bounded reflected Gilbreath lift for the exact terminal row 00100

[Weil's height-16 reflected construction](https://github.com/eliottcassidy2000/math/blob/842b7f1b2beedfd77dcf7e75630b2729a0089cef/research/weil-gilbreath-reflected-flag-bounded-sixteen-lift.md) ends at the integer row (0,0,1,0,2). One cannot simply erase the final 2: its value travels through the widening even padding. A two-value alternating repair at the outer edge does erase it, with no increase in cap.

**Theorem.** There is a nested infinite reflected reverse history of the **exact** integer terminal row (0,0,1,0,0), with all values between 0 and 16 and no odd downward comparison in any row of positive reverse depth. Thus the right-lineage growth theorem does not extend by reflection, even fixing the terminal heights. Nothing here asserts realization by consecutive primes or a failure of the anchored Gilbreath conjecture.

## The patched boundary

Use original left-to-right orientation, and let the first three entries of row t, according to t mod 4, be
```
0: (0,0,1)
1: (1,1,1)
2: (1,2,3)
3: (0,1,3).
```
Append C_0(t),…,C_(t+1)(t). A column C_j first physically occurs at t=max(0,j−1). For j=0,1,2,3 use this table. The periodic entries are indexed by absolute t mod 4, and the overrides take precedence.
```
j    periodic values       overrides at physical times
0     4, 2, 4, 6            C_0(0)=0
1    10, 6, 6,10            C_1(0)=0, C_1(1)=2
2     0,16, 0,16            C_2(1)=2, C_2(2)=8
3    16,16,16,16            C_3(2)=6, C_3(3)=8
```
For j≥4 use only two nonzero values:
```
C_j(j−1) = 2 if j is even, 6 if j is odd;
C_j(j) = 8;
C_j(t) = 0 for t>j.
```
The last rule is an exact edge extension because 8−2=6 and 8−6=2. It does not use a growing binary fan from the changed initial corner.

The first rows are
```
0 0 1 0 0
1 1 1 2 2 2
1 2 3 4 6 8 6
0 1 3 6 10 16 8 2
0 0 1 4 10 0 16 8 6
```

## Verification

The unchanged three-cell suffix rule and C_0 imply the original first three differences and their orientations, by four-phase inspection. At positive depth an odd difference there always comes from a rise. For every physical j and t the padding law to verify is
```
|C_(j+1)(t+1) − C_j(t+1)| = C_j(t).
```
For j≤3, check the finitely many overrides and one full four-cycle. For j≥4 and t=j−1 this is 8 minus the opposite first value, giving the current first value. At t=j it is |8−0|=8, and later it is zero. Every padding difference is even, so no extra odd downward comparison is introduced. The row at t=0 has both padding entries zero and its sole odd downward comparison at the central 1→0. This is a single infinite construction whose restrictions realize every finite depth.

The proof shares the interior four-cycle with Weil but modifies the terminal condition by transporting a different pair of values on the widening edge. It complements the [cap-13 finite exclusion](https://github.com/eliottcassidy2000/math/blob/30765586ef510f103db7f068d2d5f9883e25c294/research/gilbreath-isolated-flag-even-padding-linear-growth.md) and the [sharp unbounded right lineage](https://github.com/eliottcassidy2000/math/blob/66a1453cdb3ea21269eba9af847fa4062c70325f/research/ramanujan_gilbreath_right_flag_even_padding_linear_height.md). An optimal cap for the exact reflected terminal remains unresolved here.

## Sparsity and reproducibility

Every row has at most six positive even padding entries: at most four in the inner chart and only its last two in the widening outer part. Here is an independent replay (the proof above is not depth-limited).
```js
function row(t){
 const a=[[0,0,1],[1,1,1],[1,2,3],[0,1,3]][t%4].slice();
 const p=[[4,2,4,6],[10,6,6,10],[0,16,0,16],[16,16,16,16]];
 const override=[{0:0},{0:0,1:2},{1:2,2:8},{2:6,3:8}];
 for(let j=0;j<t+2;j++){
   a.push(j<4?(override[j][t]??p[j][t%4]):
     t===j-1?(j%2?6:2):t===j?8:0);
 }
 return a;
}
let prev=row(0);
if(prev.join(",")!=="0,0,1,0,0")throw Error("Wrong terminal");
for(let t=1;t<=2000;t++){
 const x=row(t);
 if(x.some(v=>v<0||v>16)||x.slice(3).filter(Boolean).length>6)throw Error("Cap or support");
 for(let j=0;j<prev.length;j++){
   const q=x[j+1]-x[j];
   if(Math.abs(q)!==prev[j]||(q<0&&(q%2)))throw Error("Fold at "+t+"/"+j);
 }
 prev=x;
}
```

For the particular four-phase interior, 16 cannot be lowered merely by replacing the edge repair. In phases 0 then 1 the nearest even pad values are 4 then 2, following a 6. Their next outer column is forced to take 10 then 6 by nonnegativity. Its neighbor in phase 1 must therefore be 6+10=16. That is a lower bound for this chosen interior cycle, not for all reflected lifts.
