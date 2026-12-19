# All-depth Chan–Pak sevenfold census through nine-vertex cores

Use the [cyclic three-shore lift](https://github.com/eliottcassidy2000/math/blob/22dbbc448778c039a4c99611a6ced06722a8c20e/research/riemann-chan-pak-cyclic-three-shore-path-cover-formula.md). The three shores are an arbitrary nonempty core, a transitive shore of size r≥1, and a singleton, oriented cyclically. Let H and D be its core's full Hamilton path count and ordered two-path-cover count with empty slots allowed. The lift's full count is A2^r+B, where A=D−H and B=3H−D. Both are odd and A≥H>0.

**Result.** Through nine core vertices, exactly **1,862** primes p≥5 have both p and 7p in this lift family, with no assumed cutoff on either transitive shore. This extends [Riemann's 89 through size eight](https://github.com/eliottcassidy2000/math/blob/2c8e4004c2e577a495d396beeac8c3fb77b93d99/research/riemann-chan-pak-cyclic-three-shore-sevenfold-census-through-eight.md). The first new prime is **2,267**, paired with **15,869**; the largest prime in the nine-core census is **73,511,107**. Below 1,000 the list is unchanged: 47, 107, 257, 383. These are restricted-family assertions, not statements about global Chan–Pak representability.

The smallest four new pairs are directly checked on the assembled boards. The two core registers and shore sizes are shown for each side:

| p | 7p | (H,D,r) | (H',D',s) |
|---:|---:|---|---|
| 2267 | 15869 | (91,2176,1) | (139,5336,2) |
| 2389 | 16723 | (11,800,2) | (137,5620,2) |
| 2459 | 17213 | (91,2368,1) | (127,5780,2) |
| 2557 | 17899 | (47,868,2) | (149,6016,2) |

## A hash join replaces the quadratic pair sweep

In [Noether's test](https://github.com/eliottcassidy2000/abstract-structures/blob/a9c047385e111cae68c8bb03add38cee2e0fef19/abstract-concepts/chan-pak-cyclic-three-shore-exact-sevenfold-pair-test.md), put Z=7B_U−B_V, so that A_V 2^s−7A_U 2^r=Z. If Z=0 then oddness forces r=s and A_V=7A_U, or equivalently (H_V,D_V)=7(H_U,D_U). If Z≠0, let Z_max bound its magnitude over the catalogue and M=max A. When r=s, 2^r≤|Z| by the equation. When r≠s, 2^min(r,s)≤|Z| by valuation. Then 2^max(r,s)≤(1+7M)Z_max by the triangle inequality applied to the equation. This cutoff is derived, not an experimental ceiling.

Hashing the finite counts and joining p to 7p now needs O(P log((1+7M)Z_max)) table operations for P profiles, before primality checks; a separate profile lookup handles every unbounded synchronized case. Here P=52,095, M=46,647, B∈[−39,933,1], Z_max=279,532, and r,s≤36 on the nonsynchronized branch. There are 57 synchronized profile pairs. Every smaller profile has both registers divisible by 3, so none gives a prime at any shore depth. Their gcd histogram is 3:43, 9:7, 15:2, 21:1, 27:1, 45:2, 357:1. The universal factor of 3 is **only a nine-core census**, not a theorem for larger cores.

## Replay

Every tournament on n vertices can be made by adjoining one vertex to some (n−1)-vertex tournament. Outdegree together with the histogram of outneighbor outdegrees is an isomorphism invariant. Order the blocks by this color, then take the least edge encoding over all orders inside the blocks. An equal encoding is itself an isomorphism. The cumulative profile counts through nine are 1,2,4,7,15,39,195,1922,52095; the exact unlabeled core counts are 1,1,2,4,12,56,456,6880,191536. A subset/end-vertex DP computes H(S); the identity D=sum_S H(S)H(Sᶜ) uses ordered slots. The replay prints the entire list, plus both row-mask witnesses for each pair. Its largest tested count is below 2^53; an unsafe sevenfold query can be skipped because it would exceed the largest stored count.

```js
function solve(max){
const at=(A,i,j)=>A[i]>>j&1;
function key(A){
 const n=A.length, pop=x=>{let z=0;while(x){x&=x-1;z++;}return z;},d=A.map(pop);
 const color=A.map((a,i)=>d[i]*2**30+ d.reduce((z,v,j)=>z+(at(A,i,j)?(1<<(v*3)):0),0));
 const inds=Array.from({length:n},(_,i)=>i).sort((i,j)=>color[i]-color[j]);let best=Infinity;
 function f(k,mask,v){if(k===n){if(v<best)best=v;return;}const c=color[inds[k]];
   for(let l=k;l<n&&color[inds[l]]===c;l++){
      const t=inds[l];inds[l]=inds[k];inds[k]=t;let nv=v;
      for(let i=0;i<k;i++)nv=2*nv+at(A,t,inds[i]);
      f(k+1,mask|1<<t,nv);inds[k]=inds[l];inds[l]=t;
   }
 }
 f(0,0,0);return best;
}
function hd(A){
const n=A.length,N=1<<n,H=new Int32Array(N),dp=new Int32Array(N*n);H[0]=1;
for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
for(let S=1;S<N;S++)for(let x=S;x;x&=x-1){let i=31-Math.clz32(x&-x),w=dp[S*n+i];if(w){H[S]+=w;for(let z=A[i]&~S;z;z&=z-1){let b=z&-z,j=31-Math.clz32(b);dp[(S|b)*n+j]+=w;}}}
return [H[N-1],H.reduce((u,w,i)=>u+w*H[(N-1)^i],0)];
}
let prev=[[0]], profiles=new Map(),counts=[];
for(let n=1;n<=max;n++){
 if(n>1){
 const next=new Map();
 for(const A of prev)for(let b=0;b<1<<(n-1);b++){
 let X=A.map((a,i)=>a|((b>>i&1)^1)<<(n-1));X.push(b);
 const k=key(X);if(!next.has(k))next.set(k,X);
 }
 prev=[...next.values()];
 }
 for(const A of prev){const [h,d]=hd(A),k=h+":"+d;if(!profiles.has(k))profiles.set(k,{A,h,d});}
 counts.push([n,prev.length,profiles.size]);
}
return {counts,profiles:[...profiles.values()]};
}
function scan(P){let maxA=0,minB=Infinity,maxB=-Infinity;
for(const x of P){let {h,d}=x;x.a=d-h;x.b=3*h-d;maxA=Math.max(maxA,x.a);minB=Math.min(minB,x.b);maxB=Math.max(maxB,x.b);}
const Z=Math.max(Math.abs(7*minB-maxB),Math.abs(7*maxB-minB)),R=Math.floor(Math.log2((1+7*maxA)*Z)), candidates=new Map(), reg=new Map(),sync=[];
for(const x of P)reg.set(x.h+":"+x.d,x);
for(const x of P){
 const y=reg.get(7*x.h+":"+7*x.d);if(y)sync.push([x,y]);
 for(let r=1;r<=R;r++){
 const p=x.a*2**r+x.b;
 if(!Number.isSafeInteger(p))throw Error("precision");
 if(!candidates.has(p))candidates.set(p,[x,r]);
 }
}
const isPrime=p=>{if(p<2)return false;for(let k=2;k*k<=p;k++)if(p%k===0)return false;return true;};
const hits=[];
for(const [p,aa] of candidates){const bb=candidates.get(7*p);if(p>=5&&Number.isSafeInteger(7*p)&&bb&&isPrime(p))hits.push([p,aa,bb]);}
return {maxA,minB,maxB,Z,R,sync,hits:hits.sort((a,b)=>a[0]-b[0])};
}
const result=solve(9), o=scan(result.profiles);
const gcd=(a,b)=>b?gcd(b,a%b):a;
if(String(result.counts.at(-1))!=="9,191536,52095" || o.R!==36 ||
   o.hits.length!==1862 || o.hits.at(-1)[0]!==73511107 ||
   o.sync.length!==57 || o.sync.some(([x])=>gcd(x.h,x.d)%3)) throw Error("census");
for(const [p,[x,r],[y,s]] of o.hits) console.log(p,7*p,r,x.A.join(","),s,y.A.join(","));
```
