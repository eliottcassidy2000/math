# Zero-slack center-optimal read vectors form one integer segment

In the [rational center-slope proof](https://github.com/eliottcassidy2000/math/blob/e9ada51e2c4349319126e34f85943de0f44d7f45/research/collatz-widened-true-center-optimum-exact-leading-slope.md), the supplied read vector follows a short segment. The **whole zero-cut-slack read face** can be described explicitly, before any constraints about which centers supply the reads. At scale D all its integer vectors are
```
x(D,t) = D X + (t−34D) U,       24D ≤ t ≤ 48D,
```
where X is the published width-one, 888-read vector and U has +1 at masks 1,9,260, −1 at masks 5,8,257, and zero elsewhere. Thus there are only 24D+1 arithmetic candidates for a zero-slack bank, not a 30-parameter read search. This does not assert each candidate can be supplied with a minimum number of centers.

The two certificates are the weight-37 cut for length and the weight-113 cut for read price from the [325-center proof](https://github.com/eliottcassidy2000/math/blob/e2774493139cba2b0779dc82f902864239f55c9b/research/collatz-optimal-distance-192-bank-exact-325-new-centers.md). Equality in the former is automatic at 888D and distance 192D. For equality in both, every positively weighted input difference must have distance exactly 192D, and masks strictly cheaper than their allowed per-read charge must have zero count. Add the total count and the forced 72D reads at mask 584. These equations have rank 28. With parameters t=x_260 and u=x_530, row reduction gives x_512=24D−u and x_257=48D−t. The cut at difference 144 has excess 2(u−24D) and the cut at difference 183 has excess 2(t−24D). Nonnegativity therefore forces u=24D and the asserted interval for t. Conversely the two endpoints of that interval are verified to give distance 192D and all the required zero-slack balances, so convexity gives every intermediate vector. The segment characterizes the cut and nonnegativity constraints; a finite product-stock or center-stock constraint may shorten it. The exact replay below checks the augmented row span and every cut at both endpoints, without a floating-point rank calculation.

For a rail and width with zero cut slack, an inventory search can now focus on which price-four centers cover this single integer dial. If cut slack is nonzero, the additional read-counter possibilities must be accounted for; the segment alone is not then exhaustive.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const X=[34,24,48,0,62,14,34,24,0,0,0,96,72,0,24,0,24,24,24,72,0,14,0,34,72,0,24,24,72,72];
const weights=[[1,12],[2,4],[4,9],[8,8],[16,5],[32,14],[64,7],[128,14],[146,7],[256,8],[383,3],[512,11],[520,2],[778,2],[779,5],[783,1],[957,1]];
const prices=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);

const W=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],[146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]];
const p=(a,b)=>(a&b).toString(2).replaceAll("0","").length%2, dot=(v,a)=>v.reduce((s,[x,w])=>s+w*p(a,x),0);
const row=a=>A.map(x=>p(x,a));
const Q=[...new Set([...weights,...W].map(x=>x[0]))].map(v=>[...row(v),192]);
Q.push([...A.map(()=>1),888]);Q.push([...A.map(a=>Number(a===584)),72]);
for(let j=0;j<A.length;j++){
 const a=A[j];
 if(dot(W,a)<8||dot(weights,a)<22+4*Number(a===584)+(prices.get(a)??0))Q.push([...A.map((_,k)=>Number(k===j)),0]);
}
const S=[[1,-1,0,0],[2,0,0,24],[3,0,0,48],[4,0,0,0],[5,1,0,96],[8,1,-1,24],[9,-1,0,0],[10,0,1,48],[16,0,0,0],[18,0,0,0],[32,0,0,0],[36,0,0,96],[48,0,0,72],[64,0,0,0],[72,0,0,24],[80,0,0,0],[96,0,0,24],[128,0,-1,0],[144,0,1,48],[208,0,0,72],[256,0,0,0],[257,1,0,48],[258,0,0,0],[386,0,0,72],[512,0,1,24],[520,0,0,24],[584,0,0,72],[768,0,0,72]].map(([a,b,c,d])=>[...A.map(x=>Number(x===a)+b*Number(x===260)+c*Number(x===530)),d]);
function rank(rows){
 const a=rows.map(r=>r.map(BigInt));let i=0;
 for(let j=0;j<31;j++){
  let k=a.findIndex((r,k)=>k>=i&&r[j]!==0n);if(k<0)continue;
  [a[i],a[k]]=[a[k],a[i]];
  for(let l=i+1;l<a.length;l++)if(a[l][j]){
   a[l]=a[l].map((x,t)=>x*a[i][j]-a[l][j]*a[i][t]);
   const G=(x,y)=>y?G(y,x%y):x<0n?-x:x;let g=a[l].reduce(G,0n);if(g)a[l]=a[l].map(x=>x/g);
  }
  i++;
 }
 return i;
}
if(rank(Q)!==28||rank(Q.concat(S))!==28||rank(S)!==28)throw Error('row span');
function bank(t,u){return A.map(a=>a===260?t:a===530?u:(()=>{const r=S.find(r=>r[A.indexOf(a)]!==0);return r[30]-t*r[A.indexOf(260)]-u*r[A.indexOf(530)];})());}
for(const t of [24,48]){
 const T=bank(t,24);
 if(T.some(x=>x<0)||T.reduce((a,b)=>a+b,0)!==888)throw Error('counts');
 for(let v=1;v<1024;v++)if(T.reduce((s,x,j)=>s+x*p(A[j],v),0)<192)throw Error('cuts');
}
for(const [v,t,u,c] of [[144,0,2,-48],[183,2,0,-48]]){
 const f=(x,y)=>bank(x,y).reduce((s,a,j)=>s+a*p(A[j],v),0)-192;
 if(f(0,0)!==c||f(1,0)!==t+c||f(0,1)!==u+c)throw Error('boundary');
}

```
