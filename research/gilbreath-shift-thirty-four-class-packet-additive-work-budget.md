# Additive modulus cost separates two four-class fault models

For the [direct-packet model](https://github.com/eliottcassidy2000/math/blob/eace18423e8b6a38f6dcfdd184043a8c1804a742/research/gilbreath-shift-thirty-four-class-robust-residue-packets.md), keep each policy at the minimum possible worst-case report count. Charge a query the integer modulus of its packet, and minimize the maximum **sum** of those charges. This is a distinct pricing model from the [largest modulus](https://github.com/eliottcassidy2000/math/blob/3db13ba13d8a4f1dcb45275912ffa848ec5d8f0a/research/gilbreath-shift-thirty-four-class-direct-packet-sharp-modulus-caps.md) or the [worst-path product](https://github.com/eliottcassidy2000/math/blob/e3216469ab02e43959ec62430baabb0a3d067cbe/research/gilbreath-shift-thirty-four-class-packet-precision-frontier.md). It is simply a specified linear price per issued modulus, not a measured running-time model.

| Lies | Erasures | Adaptive sum | Fixed sum |
|---:|---:|---:|---:|
|0|1|459|767|
|0|2|1112|1986|
|1|0|1158|1986|
|1|1|2009|2536|
|2|0|2676|3240|
|1|2|2645|4812|

The fixed budgets for two erasures and for one lie match: both demand distance three. But the adaptive additive price is **46 less for two known erasures** at the very same four-report ceiling. At the other end, one lie plus two erasures costs **31 less** adaptively than two lies, although its fixed bank costs 1572 more. This reversal compares each model at its own count optimum (seven versus six adaptive reports). All statements preserve the assumption that direct overlapping packets suffer separately counted faults.

Computational proof: use the exact finite world partitions from the direct-packet theorem. At an adaptive state add the queried modulus to the maximum over possible successor replies, then minimize over fresh packets. For fixed policies enumerate the required number of packets and retain just those meeting every pairwise distance. No additive lower bound is inferred from a product lower bound.

```js

const P=[17,23,29,31,37,41];
const A=[[10,14,10,20,29,null],[10,14,10,16,33,null],[4,14,28,3,null,13],[10,2,10,20,null,19]];
const W=[];
for(let i=0;i<4;i++){
 const j=A[i].indexOf(null);
 for(const x of new Set(A.map(v=>v[j]??"*"))){
  const u=A[i].slice();u[j]=x;W.push({i,u});
 }
}
const X=P.flatMap((p,i)=>[[i],...P.slice(i+1).map((_,j)=>[i+j+1,i])]);
const Y=X.map(Q=>{const H={};W.forEach(({u},i)=>{const k=Q.map(q=>u[q]).join(",");H[k]=(H[k]??0)|(1<<i)});return [0,...Object.values(H)];});

function solve(W,X,Y,d,L,E){
 const all=(1<<W.length)-1, cl=Array.from({length:4},(_,j)=>W.reduce((s,x,i)=>s|(x.i===j?1<<i:0),0)), m=new Map();
 function go(S,mask,t,e){
  const union=S.reduce((a,b)=>a|b,0);if(cl.some(q=>(union&~q)===0))return -2;
  if(!t)return -1;const h=[...S,mask,t,e].join();if(m.has(h))return m.get(h);
  for(let j=0;j<X.length;j++)if(!(mask>>j&1)){
   const nm=mask|(1<<j);
   if(e&&go(S,nm,t-1,e-1)===-1)continue;
   let ok=true;
   for(const x of Y[j]) {
    const r=S.map((z,i)=>(z&x)|(i?S[i-1]&~x:0));
    if(r.some(z=>z)&&go(r,nm,t-1,e)===-1){ok=false;break}
   }
   if(ok){m.set(h,j);return j;}
  }
  m.set(h,-1);return -1;
 }
 const S=[all,...Array(L).fill(0)], j=go(S,0,d,E);return {yes:j>=0,root:X[j],states:m.size};
}

const opt=function opt(d,L,E){const all=(1<<W.length)-1,cl=Array.from({length:4},(_,j)=>W.reduce((s,x,i)=>s|(x.i===j?1<<i:0),0)),m=new Map();function go(S,mask,t,e){let V=S.reduce((x,y)=>x|y,0);if(cl.some(x=>(V&~x)===0))return 0;if(!t)return Infinity;let key=[...S,mask,t,e].join();if(m.has(key))return m.get(key);let b=Infinity;for(let j=0;j<X.length;j++)if(!(mask>>j&1)){let add=X[j].reduce((x,i)=>x*P[i],1),nm=mask|(1<<j),worst=e?go(S,nm,t-1,e-1):0;if(add+worst>=b)continue;for(let y of Y[j]){let z=S.map((s,i)=>(s&y)|(i?S[i-1]&~y:0));if(z.some(Boolean))worst=Math.max(worst,go(z,nm,t-1,e));if(add+worst>=b)break;}b=Math.min(b,add+worst);}m.set(key,b);return b;}return go([all,...Array(L).fill(0)],0,d,E);};
const DF=[[31,37],[17,29,31],[23],[17,29,31],[23,31],[17,23,29,31,41]];
const F=X.map(a=>[a.reduce((s,j)=>s*P[j],1),DF.map(z=>+a.some(i=>z.includes(P[i])))]).sort((a,b)=>a[0]-b[0]);
function fixed(e,d){
 let b=Infinity;
 function go(i,t,c,v){
  if(c>=b)return;if(v.every(x=>x>=e)){b=c;return;}
  if(!t||F.length-i<t||v.some((x,j)=>x+Math.min(t,F.slice(i).filter(a=>a[1][j]).length)<e))return;
  const [s,p]=F[i];go(i+1,t-1,c+s,v.map((x,j)=>x+p[j]));go(i+1,t,c,v);
 }
 go(0,d,0,Array(6).fill(0));return b;
}
const data=[[0,1,3,3],[0,2,4,4],[1,0,4,4],[1,1,5,6],[2,0,6,8],[1,2,7,10]];
if(JSON.stringify(data.map(([l,e,d,f])=>[opt(d,l,e),fixed(2*l+e+1,f)]))!=="[[459,767],[1112,1986],[1158,1986],[2009,2536],[2676,3240],[2645,4812]]")throw Error("sum budget");
```
