# The sevenfold subgroup already excludes scale two

The [Singer normalizer of order 21](https://github.com/eliottcassidy2000/math/blob/5a24d6c29418f50290fbbcd25c100048c235313e/research/septenary39-singer-normalizer-all-scales-from-three.md) admits nonnegative integral multiples of D at every scale from three on. It excludes scale two, but its index-three subgroup of order seven could in principle allow more. It does not: **the order-seven subgroup also admits exactly the positive scales d≥3**. This includes repeated rows and uses the full 5,040-row universe.

There are 719 seven-orbits and seven fixed rows. The 1,225 triple cells form 175 seven-orbits. A row-orbit incidence column is constant on each cell-orbit, and is recovered by summing the entries in that orbit and dividing by seven. Thus it is enough to enforce the 175 integral demands. At scale two, 559 row-orbit columns fit the initial cell capacities. At each step, choose an uncovered cell, enumerate every nonnegative orbit multiplicity combination paying it exactly, and check all remaining capacities. This exact search exhausts **39,415 nodes** and has no witness. At scale one the same implementation needs only 17 nodes, agreeing with the known [Singer obstruction](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md).

The positive witnesses for 3, 4, 5 in the normalizer are automatically sevenfold. Addition then covers every larger integer. No exclusion is made for asymmetric banks at scales one or two.

## Replay

```js
const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}
const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0));
const gi=V.map(x=>g.indexOf(x)+1);
const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
const apply=P=>gi.map(x=>gt[P[x-1]-1]);
const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));

const tc=T.map(S=>ID.get(idx(S.map(x=>g[x-1])))),tr=T.map(S=>ID.get(idx(S.map(x=>gt[x-1]))));
const Cidx=Array(1225).fill(-1),want=[];
for(let s=0;s<1225;s++)if(Cidx[s]<0){let j=s;do{Cidx[j]=want.length;j=35*tc[Math.floor(j/35)]+tr[j%35];}while(j!==s);want.push(desired[s]);}
const seen=new Set(),names=[],vec=[],give=[];
for(const P of perms)if(!seen.has(P.join())){
 let Q=P,sz=0;const v=new Uint8Array(want.length);
 do{seen.add(Q.join());sz++;for(const k of cells(Q))v[Cidx[k]]++;Q=apply(Q);}while(Q.join()!==P.join());
 const m=Array.from(v,(v,i)=>[i,v/7]).filter(r=>r[1]);
 if(m.some(([,v])=>v%1))throw Error("orbit summary");
 names.push(P.join(""));vec.push(m);give.push(sz);
}
function solve(d,limit){
 const D=want.map(v=>v*d), id=vec.map((_,i)=>i).filter(i=>vec[i].every(([k,v])=>v<=D[k])),n=id.length;
 const Z=vec.filter((_,i)=>id.includes(i)),H=D.map(()=>[]);
 for(let j=0;j<n;j++)for(const [k,v] of Z[j])H[k].push([j,v]);
 const max=z=>z.reduce((n,[k,v])=>Math.min(n,Math.floor(D[k]/v)),1e9);
 let nodes=0,cut=false;
 function f(S){
 if(++nodes>limit){cut=true;return null;}
 const cap=Z.map(max);let best=null,bc=-1,m=Infinity;
 for(let i=0;i<D.length;i++)if(D[i]){
  const H0=H[i].filter(([j])=>cap[j]); if(H0.reduce((n,[j,e])=>n+cap[j]*e,0)<D[i])return null;
  const t=H0.length/Math.max(...H0.map(z=>z[1]));
  if(t<m){best=H0;bc=i;m=t;}
 }
 if(!best)return S.slice();
 best.sort((a,b)=>b[1]-a[1]);const suf=Array(best.length+1).fill(0);
 for(let t=best.length-1;t>=0;t--)suf[t]=suf[t+1]+cap[best[t][0]]*best[t][1];
 function fill(t){
  if(!D[bc])return f(S);
  if(suf[t]<D[bc])return null;
  const [j,e]=best[t],max0=max(Z[j]);
  for(let h=Math.max(0,Math.ceil((D[bc]-suf[t+1])/e));h<=max0;h++){
    if(h){for(const [k,v] of Z[j])D[k]-=h*v;S.push([names[id[j]],h,give[id[j]]]);}
    const x=fill(t+1);if(h){S.pop();for(const [k,v] of Z[j])D[k]+=h*v;}
    if(x||cut)return x;
  }
  return null;
 }
 return fill(0);
 }
 const w=f([]);return {d,n,nodes,cut,w};
}

if(want.length!==175||vec.length!==726)throw Error("orbit count");
for(const [d,n,nodes] of [[1,221,17],[2,559,39415]]){
 const r=solve(d,200000);
 if(r.n!==n||r.nodes!==nodes||r.cut||r.w)throw Error("scale "+d);
}
```
