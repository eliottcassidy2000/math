# Sharp modulus caps at the optimal robust report budgets

Use [the four-class direct CRT-packet model](https://github.com/eliottcassidy2000/math/blob/eace18423e8b6a38f6dcfdd184043a8c1804a742/research/gilbreath-shift-thirty-four-class-robust-residue-packets.md). A query measures a fresh squarefree product of at most two of the six informative primes. A lie acts on a whole packet, an erasure is located, and no packet is reread. Membership in the four-class union is promised. Fix the respective minimum report counts already proved for fixed and adaptive policies, then minimize the largest queried modulus (over all branches).

| Lies | Erasures | Minimum adaptive modulus cap | Minimum fixed modulus cap |
|---:|---:|---:|---:|
|0|1|391|713|
|0|2|667|851|
|1|0|713|851|
|1|1|851|851|
|2|0|851|851|
|1|2|851|851|

In particular one lie alone does not benefit from feedback in report count, yet feedback avoids needing modulus 851. With one located erasure and no lies, the adaptive report cap is just 17·23, although the cheapest clean fixed separator used both 23 and 31.

The following exact replay restricts stock to a modulus cutoff, then runs the existing decision solver at the proven optimal depth. For the fixed bound it uses the distance conditions on the six class pairs. Candidate cutoff values are precisely the 21 available physical moduli; feasibility is monotone, so the first success is sharp. The complete table concerns direct packet faults only: a cached erroneous prime residue can damage multiple replies and is not covered. The [clean selector](https://github.com/eliottcassidy2000/math/blob/c6b474a15e7f9539e26f7bbd01ccb78d7a2a6e5f/research/gilbreath-shift-thirty-four-repair-classes-two-prime-separator.md) and the [actual prime-wheel search](https://github.com/eliottcassidy2000/math/blob/2820a6f4068a3b71c7e917f3fe215dbbad5f7a04/research/gilbreath-shift-thirty-optimal-union-of-repair-progressions.md) make different promises.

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

const prod=a=>a.reduce((s,i)=>s*P[i],1);
const caps=[...new Set(X.map(prod))].sort((a,b)=>a-b);
const diff=[[31,37],[17,29,31],[23],[17,29,31],[23,31],[17,23,29,31,41]];
const has=X.map(a=>diff.map(b=>a.some(j=>b.includes(P[j]))));
function first(l,e,d,g){
 const dist=2*l+e+1;let fc=0,ac=0;
 for(let c of caps){
  const ii=X.map((a,i)=>prod(a)<=c?i:-1).filter(i=>i>=0);
  if(diff.some((_,q)=>ii.filter(j=>has[j][q]).length<dist))continue;
  if(!fc&&ii.length>=g){
   const v=Array(6).fill(0);
   function rec(k,D){
    if(v.every(x=>x>=dist))return true;
    if(!D||ii.length-k<D||v.some((x,i)=>x+Math.min(D,ii.slice(k).filter(j=>has[j][i]).length)<dist))return false;
    const j=ii[k];has[j].forEach((h,i)=>v[i]+=+h);
    if(rec(k+1,D-1))return true;
    has[j].forEach((h,i)=>v[i]-=+h);return rec(k+1,D);
   }
   if(rec(0,g))fc=c;
  }
  if(!ac&&solve(W,ii.map(i=>X[i]),ii.map(i=>Y[i]),d,l,e).yes)ac=c;
  if(fc&&ac)return [ac,fc];
 }
}
const ans=[[0,1,3,3],[0,2,4,4],[1,0,4,4],[1,1,5,6],[2,0,6,8],[1,2,7,10]].map(a=>first(...a));
if(JSON.stringify(ans)!=="[[391,713],[667,851],[713,851],[851,851],[851,851],[851,851]]")throw Error("modulus caps");
```
