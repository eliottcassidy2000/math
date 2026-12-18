# The complete adaptive mixed-error frontier for the two-local Petersen reader

Keep the five original flags of the ten Petersen states. Read a singleton or pair XOR and never use a query twice along a branch. Replies may contain t wrong bits and e known erasures. Combining the [one-lie observer](https://github.com/eliottcassidy2000/math/blob/801bbe2ba9cf9c9a5ab44d9ad169bb7f4c85e777b/research/project-zeros-petersen-redesigned-local-fault-observer.md) and the [erasure-only frontier](https://github.com/eliottcassidy2000/math/blob/13d9f898a47627867623bdf9f79a7657cfa99e8c/research/riemann-petersen-adaptive-erasure-full-frontier.md), the exact minimum depths are:

| t | e | Adaptive depth | Fixed depth, no repeats | Sharp adaptive maximum touch count |
|---:|:---:|:---:|:---:|:---:|
| 0 | 0–4 | 4, 5, 6, 7, 8 | 4, 5, 8, 10, 15 | 1, 2, 3, 4, 5 |
| 1 | 0–2 | 7, 8, 9 | 8, 10, 15 | 3, 4, 5 |
| 2 | 0 | 10 | 15 | 5 |

No other pair (t,e) is feasible. Every optimal adaptive depth is attained at its sharp touch cap and can start with a singleton. The three mixed/new rungs (one lie with one/two erasures, or two lies) replay on 416, 1692, and 311 terminal histories respectively.

## Bounds and finite certificate

For each flag some pair of rows differs only there. Follow a common transcript for these two rows: erase the first e comparisons of that flag, then assign their opposite truthful replies alternately to the two rows. For the first 2t+e such comparisons the two remain indistinguishable. Thus the worst-case touch cap must be at least 2t+e+1. A flag appears in only five distinct tests, proving infeasibility beyond the table. For fixed depth the sharp values are the known fixed erasure frontier at target Hamming distance 2t+e+1 (and without faults a spanning tree on the five flags gives four pair tests, with kernel the unused all-five difference).

For depth lower bounds, first erase e queries. A state with zero used lies needs at least the sphere volume Σ_{i=0}^t C(m,i) among the 2^m remaining transcripts. This gives all lower bounds except ruling out depth nine at two lies. The exact state recursion below rules that out without a touch restriction beyond the physical five. More generally it rechecks one shorter than every table depth. It tracks the state subsets with zero, one, or two used lies and the whole set of used query masks. The latter determines both load and remaining depth for a fixed initial budget. The sphere test used for pruning is valid for adaptive query trees by choosing initial erasures and allowing the remaining wrong-bit subsets in fixed transcript positions. The replay independently routes each row with every allowed error and verifies that no two rows reach the same terminal transcript.

```js
const R=[3,6,12,24,17,11,22,13,26,21], U=1023;
const pc=Array.from({length:32768},(_,i)=>i?0:0);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const E=Array.from({length:31},(_,i)=>i+1).filter(i=>pc[i]<=2);
const Q=E.map(q=>R.reduce((m,x,i)=>m|((pc[x&q]&1)<<i),0));
function solve(N,e,T,cap){
 const bad=new Set();
 function f(a,b,c,n,k,used,d){
 if(pc[a|b|c]<=1)return true;
 const m=n-k,w=m*(m-1)/2, cost=(a,b,c,j)=>pc[a]*(T===2?1+j+j*(j-1)/2:T===1?1+j:1)+pc[b]*(T===2?1+j:1)+pc[c];
 if(m<1||cost(a,b,c,m)>2**m)return null;
 const key=[a,b,c,n,k,used].join();if(bad.has(key))return null;
 const P=[];
 for(let i=0;i<15;i++)if(!(used>>i&1)){
  let dn=d,badp=false;for(let j=0;j<5;j++)if(E[i]>>j&1){if((d>>(3*j)&7)>=cap){badp=true;break;}dn+=1<<(3*j);}if(badp)continue;
  const q=Q[i],v=[a&~q,(b&~q)|(T?a&q:0),(c&~q)|(T===2?b&q:0),a&q,(b&q)|(T?a&~q:0),(c&q)|(T===2?b&~q:0)];
  const s=Math.max(cost(...v.slice(0,3),m-1),cost(...v.slice(3),m-1));
  if(s<=2**(m-1))P.push([s,i,dn,v]);
 }
 P.sort((a,b)=>a[0]-b[0]);
 for(const [_,i,dn,v] of P){
  const u=used|1<<i;
  const er=k?f(a,b,c,n-1,k-1,u,dn):true;if(!er)continue;
  const l=f(...v.slice(0,3),n-1,k,u,dn);if(!l)continue;
  const r=f(...v.slice(3),n-1,k,u,dn);if(!r)continue;
  return [E[i],l,r,er];
 }
 bad.add(key);return null;
 }
 return f(U,0,0,N,e,0,0);
}function replay(tree,T,e,N,cap){
 let total=0;
 function run(S,r,t,k,used,d,n){
  if(S===true){total++;return;}
  if(!S||n>=N)throw Error("depth");
  const [mask,l,h,er]=S,i=E.indexOf(mask);
  if(i<0||used>>i&1)throw Error("repeat or nonlocal");
  const dn=d.slice();for(let j=0;j<5;j++)if(mask>>j&1&&++dn[j]>cap)throw Error("touch");
  const un=used|1<<i,v=pc[mask&R[r]]&1;
  run(v?h:l,r,t,k,un,dn,n+1);
  if(t)run(v?l:h,r,t-1,k,un,dn,n+1);
  if(k)run(er,r,t,k-1,un,dn,n+1);
 }
 // Independently collect every transcript with its decoded row.
 const seen=new Map();
 function identify(S,r,t,k,path){
  if(S===true){const old=seen.get(path);if(old!==undefined&&old!==r)throw Error("collision");seen.set(path,r);return;}
  const [mask,l,h,er]=S,v=pc[mask&R[r]]&1;
  identify(v?h:l,r,t,k,path+v);
  if(t)identify(v?l:h,r,t-1,k,path+(1-v));
  if(k)identify(er,r,t,k-1,path+"x");
 }
 R.forEach((_,r)=>{run(tree,r,T,e,0,Array(5).fill(0),0);identify(tree,r,T,e,"");});return total;
}
const rows=[[0,0,4],[0,1,5],[0,2,6],[0,3,7],[0,4,8],[1,0,7],[1,1,8],[1,2,9],[2,0,10]];
for(const [t,e,N] of rows){
 const cap=2*t+e+1, sol=solve(N,e,t,cap);
 if(!sol||sol[0]!==1)throw Error("existence");
 if(solve(N-1,e,t,5))throw Error("smaller depth");
 console.log([t,e,N,cap,replay(sol,t,e,N,cap)]);
}
```
