# Fixed total span creates a re-entrant wheel obstruction at the Euler seam

In the [two-ended Euler fence](hadamard-gilbreath-two-ended-euler-fold-fence.md), keep the same shared 38 half-gaps and add x on the left and y on the right. Its apex is |A(x)−B(y)|. Independent endpoint caps allow a binary apex once the cap reaches 52, but preserving the total span is a different problem. Putting S=x+y gives a one-dimensional integral constraint. The actual adjacent-prime union has S=16.

**Fixed-total result.** For nonnegative integer endpoints with a fixed sum S, attainable apices form a gapless progression of step two, all of parity S mod 2 for this seam. At S=16 every redistribution gives exactly 12. Binary repair first becomes possible at S=53; from then on the minimum is S mod 2 (exact zero first at S=54). A value attained at a larger S is a synthetic control, not a new prime claim.

**Preserve the wheel as well.** If both endpoints retain their original residues mod 30 in half-gap units, write x=8+30j and y=8+30l, j,l≥0, k=j+l. The minimum apex is

```
k             0,1     2,…,8     9     even ≥10     odd ≥11
minimum       12         0     14           10           20
```

Thus wheel-preserving repair is possible at the seven totals 76,106,...,256 and **never** at any larger admissible total. Raising a cap in the independent model never removes a repair; raising the prescribed span here does. The map distinguishes a shared length budget from mere upper fences.

## Proof

A fold at adjacent integers changes by ±1, so A(x)−B(S−x) changes by 0 or ±2. Parity is fixed because each constituent fold is congruent to subtraction modulo two. Absolute values preserve the step bound and parity, which proves the gapless assertion. In the listed folds the sums of the left and right levels are 204 and 74. Thus A(x)=x−204 for x≥204 and B(y)=y−74 for y≥74; when S≥216 the two ends x=0,S have opposite weak signs since A(0)=0 and B(0)=12. The gapless assertion gives the appropriate minimal parity value. The finite first 216 totals are directly verified below.

On the wheel the left values are zero for j≤6, then 30j−196; right values are 12,12,0 for l=0,1,2, then 30l−66. For k≥10, j≤6 forces l≥4 and apex at least 54; l≤2 forces j≥8 and apex at least 32. In the remaining tail-tail regime the signed difference is 30(j−l)−130. The lattice point nearest zero takes j−l=4 for even k and j−l=5 for odd k, both feasible in their asserted ranges. Checking k≤9 finishes.

```js
const L=[27,24,17,11,11,9,6,4,4,4,3,2,1,1,13,12,0,0,4,2,0,2,14,13,2,1,1,0,1,0,5,4,1,1,2,2,0,0],R=[9,4,6,4,4,3,1,0,2,1,1,1,1,1,0,1,0,1,0,0,0,0,1,23,0,0,0,2,1,0,1,3,0,1,0,2,0,0];
const f=(p,x)=>p.reduce((v,h)=>Math.abs(v-h),x), A=x=>f(L,x), B=y=>f(R,y);
const apex=(x,y)=>Math.abs(A(x)-B(y));
for(let S=0;S<216;S++){
  const V=Array.from({length:S+1},(_,x)=>apex(x,S-x));
  if(S===16&&V.some(v=>v!==12))throw Error("original total");
  if(S<53?Math.min(...V)<=1:Math.min(...V)!==(S%2))throw Error("first repair");
}
for(let j=0;j<=6;j++)if(A(8+30*j)!==0)throw Error("left prefix");
if([0,1,2].map(j=>B(8+30*j)).join()!=="12,12,0")throw Error("right prefix");
for(let k=0;k<=9;k++){
  const v=Math.min(...Array.from({length:k+1},(_,j)=>apex(8+30*j,8+30*(k-j))));
  if(v!==(k<2?12:k===9?14:0))throw Error("wheel onset");
}
```
