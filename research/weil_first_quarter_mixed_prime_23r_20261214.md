# The first genuine quarter for sheets {2,3,r}

**Exact finite certificate plus a uniform argument.** For every prime r≥5 and bank exactly {2,3,r}, the first normalized padded degree with denominator four is **r+25/4**, attained by one footprint up to sign. Through r+27/4 there is just one other quarter footprint up to sign, at r+27/4. For r=5 these are 45/4 and 47/4. This sharpens the [47/4 witness](https://github.com/eliottcassidy2000/math/blob/e1642a6dd7aba3a68e06b068203989611121a0fd/research/mixed_prime_quarter_cost_three_axis_trade_20261214.md); this is not a statement for larger banks or an Erdős solution.

## Reduction and witness

Use the [exact prefix norm and prime-free blocks](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). Write K=r+27/4. Blocks binary in any direction contribute only half-units; at least one block must be high in all three directions. Its prime-free index b must be 1, since every other index has b≥5 and is charged at least br for a high r-cell. The r-exponents are 0,1,2 because r²>K. Call the resulting two-axis slices U,V,W. They each sum to zero on every line; W is entrywise divisible by r and V=−U−W. The cost along the r-axis alone is (||U||₁+||W||₁)/4.

For r≥7, K<2r. The [marked-site bound](https://github.com/eliottcassidy2000/math/blob/main/research/mixed_prime_first_fraction_two_smallest_sheets_20261214.md) applied to W gives |W(i,j)|≤||W||₁/4<2r. Nonzero entries are ±r and cannot lie at high 2- or 3-exponents. Hence W=rB, up to sign, for the ordinary binary square B with top-left entry +1. This leaves ||U||₁/4≤27/4. For r=5 directly enumerate W with ||W||₁/4≤47/4 by dividing its entries by 5. There are five possible nonzero W up to sign; the same enumeration lists U under its leftover bound.

The first footprint for every r uses W=rB and
```
U =  -4   1   3
      2   1  -3
      2  -2   0
```
with other coordinates zero and V=−U−W. Its exact prefix numerator is 8r+50 (the normalizing divisor is 8). The second footprint has W=rB and U=−B+T₂T₃B in this orientation. Additional nonzero blocks have cost ≥1, but the two quarter degrees differ by only 1/2, so no extra block fits in the reported quarter census.

## Why the finite computation covers unbounded r

In any two-axis zero-line array U, the four boxes cut out by a row subset and a column subset have signed sums ± the marked box sum. Thus every rectangular sum of U has magnitude ≤||U||₁/4≤27/4, hence ≤6. This uses the [signed product chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md), extending the marked single-site bound to all partial rectangles. Each incoming or outgoing prefix in the three-axis norm is of the form ar+b with |b|≤6: terms surviving from U are rectangular sums, including a single cell. For r≥7 each absolute value is affine with integer slope and constant of magnitude ≤6. Each candidate axis cost is therefore affine with integer slope and constant of magnitude ≤12. At r≥25 the candidate with highest slope wins (ties in slope go to the largest constant). The sum of winning slopes is 8, since those slopes alone are the exact prefix numerator for the pure trade [0,−B,B] whose normalized cost is 1. Consequently C(r)−8r is constant for every retained U once r≥25. It suffices to check r=5 separately and the finite integer range 7–25.

## Reproduction

The enumerator uses the rectangular bound to bound each exponent: an exponent e on sheet s requires coefficient divisible by s^max(e−1,0). After dividing by the known factor d (d=5 for W at r=5), the budget is B/d. Each row is generated with zero sum; the last row is forced by the column sums. Prefix norms use all sites, including internal zero weights. Positive first nonzero W anchors the global sign. At r=5 there are 343 candidate pairs before the final prefix test. For the r≥7 proof the same bank of 331 U arrays suffices throughout.
```javascript
function arrays(B,d=1){
 const m=2+Math.floor(Math.log(B/d)/Math.log(2)+1e-9),n=2+Math.floor(Math.log(B/d)/Math.log(3)+1e-9);
 if(m<2||n<2)return [];
 const L=Math.floor(4*B/d), ans=[];
 const norm=a=>a.reduce((u,v)=>u+Math.abs(v),0);
 const add=(a,b)=>a.map((v,j)=>v+b[j]);
 function rec(i,s,c,stack){
  if(i===m-1){const row=s.map(v=>-v);if(norm(row)<=c&&row.every((v,j)=>v%(2**Math.max(0,i-1)*3**Math.max(0,j-1))===0))ans.push([...stack,row].map(R=>Array.from({length:4},(_,j)=>(R[j]||0)*d)).concat(Array.from({length:5-m},()=>[0,0,0,0])));return}
  let row=[];const M=2**Math.max(i-1,0);
  function vec(j,left,sum){
   const step=M*3**Math.max(0,j-1);
   if(j===n-1){if((-sum)%step===0&&Math.abs(sum)<=left){row[j]=-sum;const t=add(s,row);const rem=left-Math.abs(sum);if(norm(t)<=rem)rec(i+1,t,rem,[...stack,row.slice()]);}return;}
   for(let v=Math.ceil(-left/step)*step;v<=left;v+=step){row[j]=v;vec(j+1,left-Math.abs(v),sum+v);}
  }
  vec(0,c,0);
 }
 rec(0,Array(n).fill(0),L,[]);return ans;
}
function cost(A){let C=0;for(let i=0;i<5;i++)for(let j=0;j<4;j++)for(let k=0;k<3;k++){
 const w=A[k][i][j];let a=0,b=0,c=0;
 for(let l=0;l<i;l++)a+=A[k][l][j];
 for(let l=0;l<j;l++)b+=A[k][i][l];
 for(let l=0;l<k;l++)c+=A[l][i][j];
 C+=Math.max(Math.abs(a)+Math.abs(a+w),Math.abs(b)+Math.abs(b+w),Math.abs(c)+Math.abs(c+w));
 }return C;
}
function run(){
const L=A=>A.flat().reduce((s,v)=>s+Math.abs(v),0);
const cache={}, W=arrays(11.75,5).filter(A=>A.flat().find(v=>v)!==undefined&&A.flat().find(v=>v)>0);let pairs=0,h={},first=[];
for(const w of W){
 const B=11.75-L(w)/4;if(B<1)continue;
 const U=cache[B]??=arrays(B);
 for(const u of U){pairs++;
 const v=u.map((row,i)=>row.map((x,j)=>-x-w[i][j]));
 const a=[u,v,w], C=cost(a);
 if(C<=94 && C%4===2){h[C]=(h[C]||0)+1;first.push([C,a]);}
 }
}
return {W:W.length,pairs,h,first:first.filter(a=>a[0]===Math.min(...Object.keys(h).map(Number))).slice(0,20),sizes:Object.fromEntries(Object.entries(cache).map(([B,A])=>[B,A.length]))};
}
function family(r){
 const W=Array.from({length:5},(_,i)=>Array.from({length:4},(_,j)=>i<2&&j<2?(i===j?r:-r):0));
 const counts={};
 for(const U of arrays(6.75)){
  const V=U.map((row,i)=>row.map((x,j)=>-x-W[i][j]));
  const E=cost([U,V,W])-8*r;
  if(E<=54&&E%4===2)counts[E]=(counts[E]||0)+1;
 }
 return counts;
}
const A=run();
if(JSON.stringify(A.h)!=='{"90":1,"94":1}'||A.pairs!==343)throw Error("base");
for(let r=7;r<=25;r++){
 if(JSON.stringify(family(r))!=='{"50":1,"54":1}')throw Error(r);
}

```
