# All 40-guard completions of the fixed cap-144 first stage are pair matchings

Keep the seventeen promoted guards of [the sharp 40-prime bank](https://github.com/eliottcassidy2000/math/blob/c14c407cae6f6e6dcff74d50154a2f8b83e47631/research/gilbreath-cap144-exact-40-crt-guards.md). Shannon [enumerated five rainbow-pair completions](https://github.com/eliottcassidy2000/math/blob/ff311eda914c6b01252886ff5ec057add9986fbc/research/gilbreath-cap144-42-guard-cutoff-and-crt-modulus-reduction.md), each requiring prime 313. This is exhaustive even if the remaining 23 guards are allowed to include a three-site guard or ordinary singleton guards: **none of those alternatives works**. Thus the five pair completions, and the sharp largest prime 313, are exhaustive under the fixed seventeen choices. This does not prove that a different set of initial choices needs prime 313.

## Why only one exceptional branch remains

There are 46 residual sites. Among all allowed layers at unused primes, exactly one covers more than two: residue 23 mod 73 hits **96, 242, 315**. This is checked through the span 341, beyond which a guard covers at most one site. Without that exceptional layer, 23 guards must cover disjoint pairs to reach all 46. With it, there are 43 sites and at most 22 other guards, so at most one site may be assigned to a single-site guard. The remaining assigned pairs must form a distinct-prime matching. A single site assigned to a guard can still use a layer hitting another already-covered site; the replay permits such cases, and also allows an arbitrary fresh singleton above the span. This is not an independent optimization of the promoted subset, and does not assert actual primality.

The exhaustive matching-with-one-singleton replay below fails in the exceptional branch (tested through all eligible layers plus a fresh singleton). Its no-exception branch fails through 311 and gives the known witness at 313. A direct check of the original certificate confirms all 145 unmarked sites are covered after the three forced guards.

```js
function flexible(active,cap){
 const W=[0,12,18,36,90,162,227,257,305,323,335,341],F=[[3,1],[5,4],[7,2]],X=Array.from({length:342},(_,i)=>i).filter(i=>!W.includes(i)&&[...F,...active].every(([p,r])=>i%p!==r)),P=[];
 for(let p=3;p<=cap;p+=2)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
 const B=X.map((_,i)=>1n<<BigInt(i)),all=(1n<<BigInt(X.length))-1n,G=X.map(()=>[]),one=X.map(()=>[]),hyper=[];
 for(const p of P.filter(p=>p>7&&!active.some(([q])=>p===q))){
  const O=new Set(W.map(x=>x%p)),A=Array.from({length:p},()=>[]);X.forEach((x,i)=>{if(!O.has(x%p))A[x%p].push(i);});
  const c=1n<<BigInt(P.indexOf(p));for(let r=0;r<p;r++){
   const T=A[r];if(T.length>2)hyper.push([p,r,c,T]);
   if(T.length===2){const [i,j]=T;G[i].push([j,p,r,c]);G[j].push([i,p,r,c]);}
   if(T.length<=2)for(const j of T)one[j].push([p,r,c]);
  }
 }
 if(cap>=341)for(let i=0;i<X.length;i++)one[i].push([347,X[i],1n<<BigInt(P.length)]); if(hyper.length>1)throw Error("multiple");
 let count=0,yes=null;
 function solve(M,U,singles,pre){
  let seen=new Set(),cur=[];
  function go(R,U,singles){
   count++;if(!R){yes=[...pre,...cur];return true;}
   const key=R.toString(36)+","+U.toString(36)+","+singles;if(seen.has(key))return false;
   let i=-1,L=null,iso=0;
   for(let j=0;j<X.length;j++)if(R&B[j]){const a=G[j].filter(([k,p,r,c])=>(R&B[k])&&!(U&c));if(!a.length)iso++;if(!L||a.length<L.length){i=j;L=a;}}
   if(iso>singles)return false;
   let T=R^B[i];
   for(const [j,p,r,c] of L){cur.push([p,r]);if(go(T^B[j],U|c,singles))return true;cur.pop();}
   if(singles)for(const [p,r,c] of one[i])if(!(U&c)){cur.push([p,r]);if(go(T,U|c,singles-1))return true;cur.pop();}
   seen.add(key);return false;
  }
  return go(M,U,singles);
 }
 for(const [p,r,c,T] of hyper){const R=T.reduce((m,i)=>m^B[i],all);if(solve(R,c,1,[[p,r]]))return {cap,count,yes,hyper:true};}
 solve(all,0n,0,[]);return {cap,count,yes,hyper:false};
}
const A=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[31,17],[37,4],[41,38],[43,38],[47,37],[53,47],[61,3],[67,21],[71,42],[79,53],[89,35]], original=[[149,96],[97,95],[191,60],[113,108],[137,63],[173,87],[197,123],[151,146],[131,16],[157,101],[83,75],[59,6],[181,71],[103,77],[73,27],[101,64],[127,61],[313,5],[107,62],[109,13],[139,68],[277,8],[199,92]];
const u=flexible(A,311),v=flexible(A,313),w=flexible(A,341);
if(u.yes||!v.yes||v.hyper||!w.yes||w.hyper||u.count!==3343||
   w.count!==3856||JSON.stringify(v.yes)!==JSON.stringify(original))
 throw Error(JSON.stringify({u,v,w}));
```
