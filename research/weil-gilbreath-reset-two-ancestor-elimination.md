# Exact deeper Gilbreath reset caps without scanning the last two ancestor heights

In the [four-tick cap](https://github.com/eliottcassidy2000/math/blob/15b9772c88ea3d849987f91b73169511a2afdfd4/research/nemenyi-gilbreath-sharp-four-tick-reset-cap.md), witnesses can take all first differences equal. **That fails already at five ticks:** the box (3,2,1,0,0) has exact height 1, attained by the same input, with chronological predecessor heights (3,1,0,0,1). The last two zero caps force any equal-difference witness to have all first differences zero and thus output zero. Here is a general exact rectangular-cap algorithm: fix the first k−2 ancestor heights, then eliminate the last **two** cap sizes in arithmetic work depending only on k, not on how large those caps are. It also works with prescribed parity marks.

## First elimination: fold the last coordinate as an interval

Write the initial ancestor row a₀,…,a_(k−1). For the usual absolute adjacent differences let y_i be the leftmost cell of row i, starting y₀=a₀. After a target reflection and no further reflection the largest formal residual is H=a₀−Σ_(i=1)^(k−1)y_i, attained from target height zero if H>0. For this test a nonpositive H gives no positive branch. Thus we want the largest H over the cap box.

Fix the prefix through a_(k−2) and let v_i be the rightmost cell of its i-th difference row, 0≤i≤k−2. When a last ancestor e is appended, the new rightmost cell starts at e and then successively folds in v₀,v₁,…,v_(k−2); just the final y_(k−1) changes among the y_i. If e ranges through the integers [0,E], the attainable current values always fill an integer interval [L,U]. Under one fold by v, the exact new endpoints are
```
 L' = max(0,L−v,v−U),           U' = max(U−v,v−L).
```
This is an interval image, not independent optimization of multiple temporal cells. After the last fold the lower endpoint is the smallest feasible y_(k−1), so the best last ancestor has been eliminated without a scan. It is reconstructible by reversing the folds and picking a preimage in the previous interval.

## Second elimination: a bounded piecewise-affine calculation

Now fix only the prefix through a_(k−3) and let d=a_(k−2) range over [0,D]. On that interval compute the prefix difference triangle with d as the single variable. Each cell is a continuous piecewise-affine function with integer affine coefficients and rational breakpoints, using real absolute value. Form L(d),U(d) by the previous folded interval recurrence. Sums, differences and maxima preserve this class. Thus
```
 H(d)= a₀ − Σ_(i=1)^(k−2)y_i(d) − L_(k−1)(d)
```
is piecewise affine, and its values at integers are exactly the best formal residuals. On any affine interval the maximum over its integer points is at its first or last such point. Merge breakpoints exactly, splitting a pair of affine functions only at their intersection, and test those endpoints. The number of affine pieces is bounded as a function of k alone, since the computation has finitely many gates depending only on k. To compute the cap of the entire box simply enumerate the first k−2 entries, not the last two. At k=5 this changes the brute scan from five bounded heights to three, with an exact finite piecewise-affine calculation for the last pair. No small formula in the cap variables is assumed.

For parity-marked ancestors restrict d and e to the required residues. For each d residue class the parity of every subsequent v_i is fixed by the previous prefix. The image of a parity interval under the fold is again a parity interval, and in the lower-endpoint rule replace zero by the required output parity (0 or 1). This is exact: if v lies inside the interval the smallest distance is that parity, and if v lies outside it the nearer endpoint already gives a distance of that parity. Keep the same upper rule and select the first and last integers of the prescribed d parity on every affine piece. Chronological predecessor parity marks can be converted to the original ancestor parities by the triangular mod-2 Pascal map.

## Exact small comparison

The replay compares the elimination with a direct scan of the last pair in all **16,807** choices of fixed first three heights and last two caps through 6. This test is of the unmarked version; the marked formula follows from the parity-interval argument above. The code uses floating breakpoint coordinates for this bounded replay only; rational intersections and exact floor/ceil give arbitrary-precision implementation of the proof.

The [three-tick marked cap](https://github.com/eliottcassidy2000/math/blob/99dc1c39cfe917a39f25a51f7596c32371a3aba2/research/shannon-gilbreath-three-tick-great-grandparent-cap-and-binomial-cuts.md) clarifies why the mark belongs to the same branch. The [row-238 terminal tolerance](https://github.com/eliottcassidy2000/math/blob/00343c997c3cc02a3839cee0104003940661bd21/research/weil-gilbreath-row238-terminal-gap-sharp-threshold.md) uses an interval evolution in the opposite orientation, from one variable input on real frozen ancestry. The [weighted Pascal seam decoder](https://github.com/eliottcassidy2000/math/blob/cc149613790b6b8342e6391a2ee4f5b1abfee628/research/weil-gilbreath-near-dyadic-seam-alias-and-dual-decoder.md) elimination likewise leaves a small exact residual computation rather than combining incompatible local minima. This cap algorithm is local; it does not certify a wider append range or prove Gilbreath.

```js

const cf=(s=0,t=0,D)=>[[0,D,s,t]];
function combine(A,B,max){
 let out=[],i=0,j=0;
 while(i<A.length&&j<B.length){
  let a=A[i],b=B[j],l=Math.max(a[0],b[0]),r=Math.min(a[1],b[1]);
  if(r>=l){
   if(!max)out.push([l,r,a[2]+b[2],a[3]+b[3]]);
   else {
    const d=a[2]===b[2]?Infinity:(b[3]-a[3])/(a[2]-b[2]),P=l<d&&d<r?[l,d,r]:[l,r];
    for(let h=1;h<P.length;h++){
      const x=(P[h]+P[h-1])/2,c=a[2]*x+a[3]>=b[2]*x+b[3]?a:b;
      out.push([P[h-1],P[h],c[2],c[3]]);
    }
   }
  }
  if(a[1]<=b[1])i++;if(b[1]<=a[1])j++;
 }
 return out;
}
const neg=A=>A.map(([l,r,s,t])=>[l,r,-s,-t]);
const sub=(A,B)=>combine(A,neg(B),false);
const mx=(A,B)=>combine(A,B,true);
function opt(prefix,D,E){
 // D=0 handled separately to keep segment intervals nondegenerate.
 if(!D){let a=[...prefix,0],right=[];
  while(a.length){right.push(a.at(-1));a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
  let L=0,U=E;for(const v of right){[L,U]=[Math.max(0,L-v,v-U),Math.max(U-v,v-L)];}
  a=[...prefix,0];let val=a[0];while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));val-=a[0];}
  return val-L;
 }
 let row=prefix.map(v=>cf(0,v,D)).concat([cf(1,0,D)]),R=[],score=row[0];
 while(row.length){R.push(row.at(-1));row=row.slice(1).map((x,i)=>{let z=sub(x,row[i]);return mx(z,neg(z));});if(row.length)score=sub(score,row[0]);}
 let L=cf(0,0,D),U=cf(0,E,D);
 for(let v of R){[L,U]=[mx(cf(0,0,D),mx(sub(L,v),sub(v,U))),mx(sub(U,v),sub(v,L))];}
 let best=-Infinity;
 for(let [l,r,s,t] of sub(score,L)){
  const a=Math.ceil(l-1e-9),b=Math.floor(r+1e-9);if(a<=b)best=Math.max(best,s*a+t,s*b+t);
 }
 return best;
}
function direct(a){let val=a[0];while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));val-=a[0];}return val;}
let trials=0;for(let A=0;A<=6;A++)for(let G=0;G<=6;G++)for(let C=0;C<=6;C++)for(let D=0;D<=6;D++)for(let E=0;E<=6;E++){
 let raw=-Infinity;for(let d=0;d<=D;d++)for(let e=0;e<=E;e++)raw=Math.max(raw,direct([A,G,C,d,e]));
 const z=opt([A,G,C],D,E);if(raw!==z)throw Error([A,G,C,D,E,raw,z]);
 trials++;
}if(trials!==16807)throw Error(trials);

```
