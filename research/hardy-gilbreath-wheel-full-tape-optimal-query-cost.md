# Exact full-tape query cost under the Gilbreath wheel

In [Weil's rooted wheel model](https://github.com/eliottcassidy2000/math/blob/e83a18ddb1dc84b61c150000f76bcb3f9fc60d10/research/weil-gilbreath-row110-wheel-prefix-2497-online-reads.md), start at 3 with all 262,144 coarse bands and parities and no observed checkpoint primes. Suppose the aim is to recover **every raw magnitude** of an arbitrary wheel-compatible tape, rather than just its row-110 seed. Then the optimal worst-case number of individually named magnitude queries is:

| Largest test prime | Two-choice marginal sites | ceil(log₂ compatible tapes) | Exact worst-case queries |
|---:|---:|---:|---:|
| 47 | 25,917 | 13,102 | **13,955** |
| 101 | 18,214 | 9,183 | **9,601** |
| 1,021 | 1,751 | 877 | **883** |

The tests are all odd primes at most the stated prime. This is an exact calculation in the relaxed wheel model; the minimax adversary is not required to produce consecutive primes. The bands' provenance fixes this one input instance, not a universal complexity invariant. A seed certificate can be much cheaper; for example [Weil's six-fold path retention](https://github.com/eliottcassidy2000/math/blob/9b14f62314dc1f5d9d8345a74ff2c84ab09eb14e/research/weil-gilbreath-row110-correlated-wheel-746-online-reads.md) uses 746 exact heights with the 47-wheel, for the actual fixture and the much weaker recovery target.

## Exact decomposition and decision-tree lower bound

Prune the layered graph by forward and backward reachability, allowing every reachable terminal state. In each of the three cases the terminal layer happens to have one viable state. Cut the graph at *every* singleton layer. Paths in adjacent sections can be chosen independently because their endpoints are fixed; the number of full tapes is the product of their section path counts. In the 47-wheel there are 10,087 two-path sections, 1,584 three-path sections, 85 four-path sections, 112 five-path sections, 13 seven-path sections, nine eight-path sections, and one each with 9, 10 and 17 paths. A nontrivial section spans at most ten raw sites.

A named reading in a section splits its remaining candidate words by one bit. The exact optimal local cost is zero for a singleton, or one plus the minimum over informative coordinates of the larger of the two residual costs. Summing these local optima gives a global strategy. It is also a lower bound against adaptivity and arbitrary interleaving: independently for each section, answer to retain the child of larger optimal cost, so its remaining cost falls by at most one per informative question. A global read touches only one section. This is why the exact query count is larger than the information floor, even though neither count assumes independence of individual raw gaps.

For example the 1,021-wheel leaves 853 two-path sections and fifteen three-path sections. Each contributes one or two queries respectively, so 883 is exact. The all-tape count there is 2^853·3^15.

```js
function sparse(lo,hi,allowed,first=3,last=null){
 const n=lo.length,L=[Int32Array.of(0)];let base=first,most=1,visits=1;
 for(let t=0;t<n;t++){
   base+=2*lo[t];const u=hi[t]!==lo[t],old=L[t],cand=[];
   for(let r of old){
      if(cand.at(-1)!==r&&allowed[base+4*r])cand.push(r);
      if(u&&allowed[base+4*(r+1)])cand.push(r+1);
   }
   L.push(Int32Array.from(cand));most=Math.max(most,cand.length);visits+=cand.length;
   if(cand.length===0||visits>12000000)throw Error(['frontier',t,cand.length,visits]);
 }
 let back=new Array(n+1),bnd=[];let live=new Set(last===null?L[n]:[(last-base)/4]),force=0,ambiguity=0,pairs=0;
 back[n]=Int32Array.from(live);if(live.size===1)bnd.push(n);if(live.size===1&&!L[n].includes([...live][0]))throw Error('endpoint unreach');
 for(let t=n-1;t>=0;t--){
   const next=new Set, u=hi[t]>lo[t];let a=false,b=false;
   for(const k of L[t]){if(live.has(k)){a=true;next.add(k);}if(u&&live.has(k+1)){b=true;next.add(k);}}
   if(u&&(!a||!b)){force++;if(a)hi[t]=lo[t];else if(b)lo[t]=hi[t];else throw Error('no transition');}
   if(a&&b)ambiguity++;
   live=next;back[t]=Int32Array.from(live);if(live.size===1)bnd.push(t);
 }
 return {force,ambiguity,most,visits,lastStates:L[n].length,bnd:bnd.reverse(),back};
}
function getLocal(back,origLo,H0){
 const v=new Uint8Array(H0+1),u=new Uint8Array(H0+1);
 let p0,d,a,b,l,h;
 function explore(t,k){
  if(t>d){u.set(v);for(let x=d;x>0;x--)for(let j=0;j<x;j++)u[j]=Math.abs(u[j]-u[j+1]);l=Math.min(l,u[0]);h=Math.max(h,u[0]);return;}
  const i=p0+t,m=origLo[i];
  if(a[i]===m&&back[i+1].includes(k)){v[t]=m;explore(t+1,k);}
  if(b[i]===m+2&&back[i+1].includes(k+1)){v[t]=m+2;explore(t+1,k+1);}
 }
 return (i,t,A,B)=>{
  p0=i;d=t;a=A;b=B;l=255;h=-1;for(const k of back[i])explore(0,k);
  if(h<0)throw Error(['empty local',i,t]);return l|(h<<8);
 }
}
function fixture(N=262144){
 const T=new Uint8Array(3700000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.at(-1)!==3681151)throw Error('sieve');
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
 const lo=raw.map(x=>x<3?x:x-(((x-3)&2)?2:0)),hi=lo.map(x=>x<3?x:x+2);
 return {P,raw,lo,hi};
}



function localCost(words,w){
  const memo=new Map();
  function cost(mask){
    if((mask&(mask-1))===0)return 0;
    if(memo.has(mask))return memo.get(mask);
    let z=99;
    for(let j=0;j<w;j++){
     let q=0;for(let i=0;i<words.length;i++)if((words[i]>>j)&1)q|=(1<<i);
     let a=mask&q,b=mask&~q;if(a&&b)z=Math.min(z,1+Math.max(cost(a),cost(b)));
    }if(z===99)throw Error("duplicates");
    memo.set(mask,z);return z;
  }
  return cost((1<<words.length)-1);
}
function exact(limit){
 const {lo,hi}=fixture(),orig=lo.slice();
 const M=new Uint8Array(4+2*hi.reduce((a,b)=>a+b,0)).fill(1);
 for(let p=3;p<=limit;p+=2)if(M[p])for(let i=p+p;i<M.length;i+=p)M[i]=0;
 const g=sparse(lo,hi,M); if(g.lastStates!==1)throw Error("not unique terminal");
 let optimization=0,dist={},err=0;const memo=new Map();
 for(let i=1;i<g.bnd.length;i++){
  const a=g.bnd[i-1],b=g.bnd[i],w=b-a;if(w===1)continue;
  const words=[];
  function go(j,k,z){
   if(j===b){words.push(z);return}
   const S=g.back[j+1],m=orig[j];
   if(lo[j]===m&&S.includes(k))go(j+1,k,z);
   if(hi[j]===m+2&&S.includes(k+1))go(j+1,k+1,z|(1<<(j-a)));
  }
  if(w>25)throw Error(w);go(a,g.back[a][0],0);if(words.length>28)throw Error(words.length);
  const key=words.join(",")+";"+w;const u=memo.get(key)??localCost(words,w);memo.set(key,u);
  optimization+=u;const h=words.length+":"+u;dist[h]=(dist[h]??0)+1;
 }
 return {limit,optimization,dist};
}
function census(limit){
 const {lo,hi}=fixture(),orig=lo.slice(),U=hi.slice();
 const M=new Uint8Array(4+2*hi.reduce((a,b)=>a+b,0)).fill(1);
 for(let p=3;p<=limit;p+=2)if(M[p])for(let i=p+p;i<M.length;i+=p)M[i]=0;
 const g=sparse(lo,hi,M);let prior=[1n],dist=new Map(),total=1n,from=0,max=0;
 for(let j=0;j<lo.length;j++){
  const A=g.back[j],B=g.back[j+1],v=B.map(()=>0);
  const next=Array(B.length).fill(0n);
  for(let i=0;i<A.length;i++)for(let k=0;k<B.length;k++){
   const d=B[k]-A[i],x=orig[j]+2*d;if((d===0||d===1)&&x>=lo[j]&&x<=hi[j])next[k]+=prior[i];
  }
  prior=next;
  if(B.length===1){
    const z=next[0];if(!z)throw Error(j);
    if(z>1n){total*=z;const key=z.toString();dist.set(key,(dist.get(key)??0)+1);max=Math.max(max,j+1-from);}
    prior=[1n];from=j+1;
  }
 }
 if(g.back.at(-1).length!==1){const z=prior.reduce((a,b)=>a+b,0n);total*=z;if(z>1n){const key=z.toString();dist.set(key,(dist.get(key)??0)+1);}}
 const bits=total.toString(2).length;const minBits=(total&(total-1n))===0n?bits-1:bits;
 return {limit,max,minBits,pathFactors:[...dist].sort((a,b)=>Number(a[0])-Number(b[0])),force:g.force,ambiguity:g.ambiguity,last:g.lastStates};
}
for(const [p,w,b] of [[47,13955,13102],[101,9601,9183],[1021,883,877]]){
 const x=exact(p),y=census(p);if(x.optimization!==w||y.minBits!==b)throw Error([x,y]);
 console.log({x,y});
}
```
