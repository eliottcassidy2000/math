# Full no-repeat erasure frontier for the two-local Petersen observer

Extend the [one-erasure case](https://github.com/eliottcassidy2000/math/blob/4d1403a7873e28371b9c25654f15ab7ce27657b5/research/project-zeros-petersen-local-adaptive-erasure-budget.md). Only the five physical flags are available. Query a singleton or the XOR of a pair, never repeating a query on a branch (or in a fixed bank); each erasure is flagged. The complete positive-erasure frontier is:

| Erasures | Fixed reads | Adaptive reads | Minimum adaptive touches per flag |
|---:|---:|---:|---:|
| 1 | 5 | 5 | 2 |
| 2 | 8 | 6 | 3 |
| 3 | 10 | 7 | 4 |
| 4 | 15 | 8 | 5 |
| ≥5 | impossible | impossible | — |

Adaptive can start at a singleton at every feasible budget. At four erasures and five touches it saves seven reads over the optimal fixed no-repeat bank. With independent repetitions allowed, the fixed value at four erasures falls to 13, leaving a five-read saving. Other fixed values in the table are unchanged.

## Lower bounds and fixed witnesses

The fifteen pairs of flags, read here as their ten two-flag combinations plus the five singletons, are the edges of K6 with a grounded sixth vertex. The ten rows have every nonempty proper physical difference support; this can be checked directly from R below. A read distinguishes exactly when its edge crosses the corresponding cut. For d=e+1, all five singleton cuts must have degree ≥d, hence at least ceil(5d/2) reads. The five-cycle works for d=2, K5 minus a two-edge matching for d=3, and K5 for d=4. For d=5 the no-repeat singleton-cut test forces all five queries touching each physical flag, hence the entire K6. With independent repeats instead, add a three-edge cover to K5; minimum singleton cut is now five, and other proper physical cuts already had size six.

For adaptive depth, the adversary can erase the first e queries, leaving ten states to be distinguished with binary replies, hence e+4. For physical load, choose two rows differing on just one named flag and erase their distinguishing reports; at least e+1 touches of that flag are needed. There are only five distinct queries touching any given flag, so five erasures defeat a no-repeat tree no matter how deep it is. The box below constructs a tree for each feasible e with both lower bounds tight. It replays all true rows on all first-hit erasure branches, ending as soon as the true row is unique. The 48, 134, 297 and 570 terminal transcripts count early stopping, not fixed-length fault-placement strings.

This extends the [one-lie fixed versus adaptive distinction](https://github.com/eliottcassidy2000/math/blob/801bbe2ba9cf9c5a5ab44d9ad169bb7f4c85e777b/research/project-zeros-petersen-redesigned-local-fault-observer.md). The ground cut is a physical-report combinatorial model, not a result about source errors or arithmetic gluing.

```js
const R=[3,6,12,24,17,11,22,13,26,21],U=1023;
const w=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const E=Array.from({length:31},(_,i)=>i+1).filter(x=>w(x)<=2);
const P=E.map(e=>R.reduce((s,x,i)=>s|((w(x&e)&1)<<i),0));
function solve(N,cap,e){
 const memo=new Set();
 function rec(a,n,k,d,used){
  if(w(a)<=1)return true;
  if(n<=k||w(a)>2**(n-k))return null;
  const key=[a,n,k,d,used].join();if(memo.has(key))return null;
  for(let i=0;i<E.length;i++){
   if(used>>i&1)continue;
   let dn=d, bad=false;
   for(let j=0;j<5;j++)if(E[i]>>j&1){if((d>>(3*j)&7)>=cap){bad=true;break;}dn+=1<<(3*j);}
   if(bad)continue;
   const un=used|1<<i, x=P[i];
   const re=k?rec(a,n-1,k-1,dn,un):true;if(!re)continue;
   const r0=rec(a&~x,n-1,k,dn,un);if(!r0)continue;
   const r1=rec(a&x,n-1,k,dn,un);if(!r1)continue;
   return [E[i],r0,r1,re];
  }
  memo.add(key);return null;
 }
 return rec(U,N,e,0,0);
}
function replay(root,e,cap,N){
 function route(x,a,k,used,t,n,node){
  if(node===true){if(a!==(1<<x))throw Error("not identified");return 1;}
  const [q,z,o,h]=node;if(n>=N||used.has(q))throw Error("read cap");
  const d=t.slice(), uu=new Set(used);uu.add(q);
  for(let j=0;j<5;j++)if(q>>j&1&&++d[j]>cap)throw Error("touch cap");
  const v=w(q&R[x])&1, m=P[E.indexOf(q)], b=v?a&m:a&~m;
  return route(x,b,k,uu,d,n+1,v?o:z)+(k?route(x,a,k-1,uu,d,n+1,h):0);
 }
 return R.reduce((v,_,i)=>v+route(i,U,e,new Set(),Array(5).fill(0),0,root),0);
}
for(let e=1;e<=4;e++){
 const T=solve(4+e,e+1,e);
 if(!T||T[0]!==1)throw Error("tree");
 console.log(e,replay(T,e,e+1,4+e));
}
```
