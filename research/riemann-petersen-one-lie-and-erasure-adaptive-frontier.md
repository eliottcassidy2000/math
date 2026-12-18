# One lie plus erasures: the Petersen observer meets both adaptive bounds

Combine the [one-lie tree](https://github.com/eliottcassidy2000/math/blob/801bbe2ba9cf9c9a5ab44d9ad169bb7f4c85e777b/research/project-zeros-petersen-redesigned-local-fault-observer.md) with the [pure erasure frontier](https://github.com/eliottcassidy2000/math/blob/13d9f898a47627867623bdf9f79a7657cfa99e8c/research/riemann-petersen-adaptive-erasure-full-frontier.md). Only two-local queries of five physical flags are allowed, with no repeat on a branch. For one unknown wrong answer and e flagged erasures, the exact bounds are:

| e | Fixed reads | Adaptive reads | Minimum adaptive touches per flag |
|---:|---:|---:|---:|
| 0 | 8 | 7 | 3 |
| 1 | 10 | 8 | 4 |
| 2 | 15 | 9 | 5 |
| ≥3 | impossible | impossible | — |

An optimal adaptive tree can start at a singleton. Fixed reports require distance e+3, so the fixed counts are exactly the corresponding pure-erasure rows, not just upper bounds.

For adaptive depth, use the erasures on the first e reports, so all ten states are still possible. The remaining m binary answers must satisfy 10(m+1)≤2^m: with padding to length m, the clean path and the m different first-wrong-answer positions are distinct transcripts for a given row, and different rows must have disjoint transcript sets. Thus m≥7. For physical load, take a pair of rows differing only at one flag. On distinguishing queries, erase the first e, then spend one lie from each of the two candidate explanations. Up to e+2 touches, the same transcript remains possible under either row even with adaptive addressing. This proves both the touch lower bound e+3 and the impossibility for e≥3 because only five distinct queries touch any one flag.

Construct by exact recursion on candidates with zero or one lie already used and the remaining common erasure budget. The pruning inequality is the same transcript count after spending the remaining erasures first. Terminal paths in the replay include no lie, no erasure and early stopping. This contrasts with [known Gilbreath reserve verification, where feedback cannot save reads in the stated regime](https://github.com/eliottcassidy2000/abstract-structures/blob/bab8dd2c8be0ab3c91573f7f7f67c179656e57e5/abstract-concepts/gilbreath-source-fault-adaptivity-no-saving.md): identifying one of ten named states and establishing a reserve threshold are different targets.

```js
const R=[3,6,12,24,17,11,22,13,26,21],U=1023;
const w=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const E=Array.from({length:31},(_,i)=>i+1).filter(x=>w(x)<=2);
const P=E.map(e=>R.reduce((s,x,i)=>s|((w(x&e)&1)<<i),0));
const W=Array.from({length:1024},(_,i)=>w(i));
function solve(N,cap,e){
 const memo=new Set();
 function rec(a,b,n,k,d,used){
  if(W[a|b]<=1)return true;
  const m=n-k;
  if(m<=0||(m+1)*W[a]+W[b]>2**m)return null;
  const key=[a,b,n,k,d,used].join();if(memo.has(key))return null;
  for(let i=0;i<E.length;i++){
   if(used>>i&1)continue;
   let dn=d, bad=false;
   for(let j=0;j<5;j++)if(E[i]>>j&1){if((d>>(3*j)&7)>=cap){bad=true;break;}dn+=1<<(3*j);}
   if(bad)continue;
   const un=used|1<<i, x=P[i];
   const re=k?rec(a,b,n-1,k-1,dn,un):true;if(!re)continue;
   const r0=rec(a&~x,(b&~x)|(a&x),n-1,k,dn,un);if(!r0)continue;
   const r1=rec(a&x,(b&x)|(a&~x),n-1,k,dn,un);if(!r1)continue;
   return [E[i],r0,r1,re];
  }
  memo.add(key);return null;
 }
 return rec(U,0,N,e,0,0);
}
function replay(root,e,cap,N){
 function route(x,a,b,k,lie,used,t,n,node){
  if(node===true){if((a|b)!==(1<<x))throw Error("not identified");return 1;}
  const [q,z,o,h]=node;if(n>=N||used.has(q))throw Error("read cap");
  const d=t.slice(), uu=new Set(used);uu.add(q);
  for(let j=0;j<5;j++)if(q>>j&1&&++d[j]>cap)throw Error("touch cap");
  const v=w(q&R[x])&1, m=P[E.indexOf(q)], M=v?m:U^m;
  return route(x,a&M,(b&M)|(a&~M),k,lie,uu,d,n+1,v?o:z)
       +(lie?route(x,a&~M,(b&~M)|(a&M),k,0,uu,d,n+1,v?z:o):0)
       +(k?route(x,a,b,k-1,lie,uu,d,n+1,h):0);
 }
 return R.reduce((v,_,i)=>v+route(i,U,0,e,1,new Set(),Array(5).fill(0),0,root),0);
}
const expected=[66,485,2065];
for(let e=0;e<=2;e++){
 const T=solve(7+e,3+e,e);
 if(!T||T[0]!==1||replay(T,e,3+e,7+e)!==expected[e])throw Error(e);
 console.log(e,expected[e]);
}
```
