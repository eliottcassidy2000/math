# Ordered calibration: runs, not distinct baseline signatures

The [shared threshold calibration](https://github.com/eliottcassidy2000/math/blob/6e7db483ebd78de1f44f917cdfd4891f6730ff77/research/collatz-petersen-shared-threshold-calibration.md) for the consecutive-coefficient 311/312-wrap Petersen bank has a smaller *algebraic* quotient on any pentagon. It has **no smaller noisy threshold budget** on any of the twelve pentagons. This answers the selected-edge question for that bank and sensor family, not for arbitrary product-cell queries.

## The general reduction

For ordered hidden coefficients let the desired output word be S(i), not necessarily distinct. Partition the list into its R maximal contiguous constant runs. With noiseless feedback the exact comparison depth is ceil(log2 R): a truthful leaf is an interval, and binary search on run boundaries attains that bound. With lies a transcript can leave separated intervals, so a colored replay is needed to certify the noisy budget; treating all repeated signatures as identified ranks is not justified.

For fixed threshold queries, two *adjacent* coefficients with different outputs have truthful transcripts differing exactly at their intervening cut. Their Hamming balls must be disjoint, requiring 2e+1 reads at each changing cut. Repeating just those cuts 2e+1 times is sufficient by majority. Thus the exact fixed budget is (2e+1)(R-1). A fixed XOR-linear decoder with arbitrary Boolean sensor functions is a different problem: it needs the affine rank of the output rows, which can be much smaller.

## Exact Petersen application

On either rail, arrange the ten coefficients in increasing order. For an edge b<c, its normalized baseline is parity(a) XOR the indicator of the closed interval [b,c] on plus and open interval (b,c) on minus. For each five-cycle retain just those five baseline bits. On plus their number of distinct signatures is 7 (four pentagons), 8 (five), or 9 (three). On minus it is 6 (one), 7 (three), 8 (six), or 9 (two). In all 24 cases every adjacent pair differs: there are ten runs, even though the words recur. The affine rank is five in all cases, but there are nine physically relevant cuts. The fixed threshold cost is 9 without errors, 27 with one, 45 with two.

Feedback with one wrong answer needs seven threshold reads; with two it needs ten. For the lower bounds below, the recurrence works directly with colors, not with an assumption that a repeated color forces its rank to be recovered. Every branch retains masks of ranks with exactly j discrepancies. A node is a leaf iff all retained ranks have the same color. The legal query family is the nine rank thresholds. The matching upper bound is the full-rank strategy of the source note. The threshold cells, including repetitions, are available there for sufficiently large boards.

```js
const E=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[i,i+5],[i+5,5+(i+2)%5]]).flat();
const C=[297,298,303,299,304,305,306,300,301,302];
function solve(w,e,D){
 const U=1023,M=new Map();
 function rec(A,k){
  let u=A.reduce((a,b)=>a|b,0),v=-1,one=true;
  for(let i=0;i<10;i++)if(u>>i&1){if(v!==-1&&v!==w[i])one=false;v=w[i];}
  if(one)return true;
  if(!k)return false;
  const key=[k,...A].join();if(M.has(key))return M.get(key);
  for(let i=1;i<10;i++){const p=(1<<i)-1,q=U^p;
   if(rec(A.map((x,j)=>(x&p)|((A[j-1]??0)&q)),k-1)&&
      rec(A.map((x,j)=>(x&q)|((A[j-1]??0)&p)),k-1)){M.set(key,true);return true;}
  }
  M.set(key,false);return false;
 }
 return rec([U,...Array(e).fill(0)],D);
}
for(let t=1;t<32768;t++){
 const es=E.filter((_,i)=>t>>i&1);
 if(es.length!==5)continue;
 const d=Array(10).fill(0); for(const [i,j] of es){d[i]++;d[j]++;}
 if(d.some(x=>x!==0&&x!==2))continue;
 for(let s=0;s<2;s++){
  const a=C.map(x=>x+s);
  const rows=es.map(([i,j])=>{const b=Math.min(a[i],a[j]),c=Math.max(a[i],a[j]);
   return [...a].sort((x,y)=>x-y).map(x=>(x&1)^Number(s?b<x&&x<c:b<=x&&x<=c));});
  const w=a.map((_,i)=>rows.reduce((x,r,j)=>x|(r[i]<<j),0));
  if(w.some((x,i)=>i>0&&x===w[i-1]))throw Error('adjacent collision');
  if(solve(w,1,6)||solve(w,2,9))throw Error('lower bound fails: '+[t,s]);
 }
}
```
