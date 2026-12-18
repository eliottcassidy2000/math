# Complete joint-fault frontier for physical cycle reads at 25

Continue the [single-lie decision trees](https://github.com/eliottcassidy2000/math/blob/2fb2e8e9258c1f42cd8b0c57894c0bb24d1d9b97/research/littlewood-first-25-adaptive-cycle-palette-seven-physical-reads.md) and [fixed/read-budget census](https://github.com/eliottcassidy2000/math/blob/074a4dfe6490d5bea5c27fd9f42c61f4cf11e13d/research/hardy-square-sum-25-cycle-palette-fault-budgets.md). The known square-label parities leave 16 cycle states. Each queried answer is one physical edge, touched at most once. We now have all possible joint budgets, rather than the small-erasure cases only.

| Wrong answers t | Possible erasures e | Sharp adaptive reads | Sharp fixed reads, in order of e |
|---|---|---|---|
| 0 | 0,1,2,3,4,5 | 4+e | 4,5,8,10,13,16 |
| 1 | 0,1,2,3 | 7+e | 8,10,13,16 |
| 2 | 0,1 | 10+e | 13,16 |

Every other nonnegative (t,e) is impossible under one physical touch. In particular two wrong bits and one erasure need **11 adaptive vs. 16 fixed reads**.

For impossibility use two cycle states differing on exactly six physical edges, as in the cited fixed-bank census. An adversary can erase up to e queries to differing edges and split the remaining disagreements between the two candidates, costing at most t lies under each if e+2t≥6. This works during feedback because it builds a common transcript online and the strategy cannot make a seventh differing physical query. For the adaptive lower bounds, force the first e queries erased. Over the remaining r binary outputs, a candidate can generate Σ_(j≤t) binom(r,j) distinct transcripts by choosing which positions lie. The 16 transcript sets must be disjoint. A bounded successful tree can be padded by dummy identical queries for the lower bound. This yields r≥4,7,10 for t=0,1,2 respectively.

The finite search below proves achievability with physical copies of the nine useful signatures. The masks are the 16-state column signatures obtained from the fundamental cycles in the [prior census](https://github.com/eliottcassidy2000/math/blob/074a4dfe6490d5bea5c27fd9f42c61f4cf11e13d/research/hardy-square-sum-25-cycle-palette-fault-budgets.md), with the zero state in bit zero. Choosing a signature consumes one available physical edge from it, and therefore one can always specify the next unused edge of that type. The masks A,B,D record candidates with exactly zero, one or two discrepancies, truncated at t. For a readable reply, candidates in the wrong half move one mask higher; an erasure leaves the masks alone but spends the edge. Unlike the Hamilton-path deletion family, the nearest distance here is six, not two.

```js
const T=[[27030,3],[65280,6],[21930,2],[43690,2],[39270,5],[52428,2],[26214,1],[38550,1],[61680,2]];
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=pc[x>>1]+(x&1);
const cap=T.reduce((q,[m,c],i)=>q+(c<<(3*i)),0);
function go(R,e,t){
 const cache=new Map;
 function f(A,B,D,r,e,C){
  const U=A|B|D;
  if(pc[U]<=1)return true;
  const k=r-e;
  if(k<=0||((1+(t>0?k:0)+(t===2?k*(k-1)/2:0))*pc[A]+
    (t===2?1+k:1)*pc[B]+pc[D])>2**k)return false;
  const key=[A,B,D,r,e,C].join(","); if(cache.has(key))return cache.get(key);
  const opts=[];
  for(let i=0;i<T.length;i++){
   const d=1<<(3*i);if(!((C>>>(3*i))&7))continue;
   const m=T[i][0],n=65535^m;
   if((U&m)&&(U&n))opts.push([Math.abs(pc[A&m]-pc[A&n]),m,n,d]);
  }
  opts.sort((a,b)=>a[0]-b[0]);
  for(const [,m,n,d] of opts)
   if((!e||f(A,B,D,r-1,e-1,C-d))&&
    f(A&m,t>0?(B&m)|(A&n):0,t===2?(D&m)|(B&n):0,r-1,e,C-d)&&
    f(A&n,t>0?(B&n)|(A&m):0,t===2?(D&n)|(B&m):0,r-1,e,C-d)){
    cache.set(key,true);return true;
   }
  cache.set(key,false);return false;
 }
 return f(65535,0,0,R,e,cap);
}
for(const [t,max,base] of [[0,5,4],[1,3,7],[2,1,10]])
 for(let e=0;e<=max;e++)if(!go(base+e,e,t))throw Error([t,e]);
```
