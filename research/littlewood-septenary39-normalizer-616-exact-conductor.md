# The 616-row normalizer carrier has exact conductor fourteen

For the named [616-row carrier and its order-21 action](https://github.com/eliottcassidy2000/math/blob/b1000ed3d2dea63b301f2f6070b2c3d318832b4d/research/weil-septenary39-explicit-nonnegative-lifts-from-fourteen.md), the possible positive nonnegative invariant scales are **8, 12, and every integer at least 14**. This pins down the conductor on that support, not on all 5,040 rows: the [unrestricted-support normalizer](https://github.com/eliottcassidy2000/math/blob/5a24d6c29418f50290fbbcd25c100048c235313e/research/septenary39-singer-normalizer-all-scales-from-three.md) already starts at three.

The earlier explicit witnesses certify 8, 12, and all scales from 14 on. To exclude all other small scales, keep the 40 orbit multiplicities integral and nonnegative. Delete duplicate equations only when their entire coefficient rows and right-hand sides agree. Repeatedly choose a nonzero demand cell with the fewest combinations of eligible columns, enumerate the exact multiplicities paying that cell, and continue in the reduced capacities. Every chosen combination is final at its charged cell: later columns cannot add to a fully paid demand. At scale 13, which witnesses sharpness of the conductor, this exact search has **158,426 nodes** and no solution. Scale 11 fails at 31,190 nodes; scale 10 at 14,489, and scale 9 at 7,093. Even allowing repeated permutations does not close those gaps.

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
const sr="2143576 6542713 1234567 5637214 1237564 5271346 1672435 5634217 1257634 5216347 1657432 7364152 1256437 5214637 1347562 5741326 1742635 7416253 1367452 5764321 1347256 5742361 1745236 5342167 1234675 5276413 1673542 5631724 3124675 7526413 7163542 3561724 1432765 5473216 1472563 5431276 1254637 1657342 5617324 3724651".split(" ");
const sc=[[8,"2211111111111100002211110000000000000000"],[12,"3311222211110000004411110000000000001111"],[14,"3112232211221110001521110000000000011011"],[15,"3313223221011101016401011100000000100120"],[17,"3114332221212211103511100100000110010002"],[18,"2012343311222221113710000000000011121011"],[19,"2213433321012201008601111100000001310111"],[21,"2220443401211110105710100011111111012102"]];
const VV=(a,b,c)=>V.map(x=>(x&1?a:0)^(x&2?b:0)^(x&4?c:0));
const gens=[VV(2,4,3),VV(1,4,6)], H=[V], hv=new Set([V.join()]);
for(const h of H)for(const g of gens){
 const q=h.map(x=>g[x-1]), k=q.join();
 if(!hv.has(k)){H.push(q);hv.add(k);}
}
if(H.length!==21)throw Error("subgroup");
const act21=(P,g)=>{
 const gi=V.map(x=>g.indexOf(x)+1);
 const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
 return gi.map(x=>gt[P[x-1]-1]);
};
const so=sr.map(p=>[...new Set(H.map(g=>act21([...p].map(Number),g).join("")))]);

const CC=so.map(O=>{
 const q=new Int32Array(1225);
 for(const p of O)for(const j of cells([...p].map(Number)))q[j]++;
 return q;});
const M=new Map();for(let i=0;i<1225;i++){const k=CC.map(v=>v[i]).join()+"/"+desired[i];if(!M.has(k))M.set(k,i);}
const RR=[...M.values()],A=CC.map(z=>RR.map(i=>z[i])), b=RR.map(i=>desired[i]);

function solve(C,b){
 const n=C.length,m=b.length;
 const rows=b.map((_,i)=>C.map((c,j)=>[j,c[i]]).filter(x=>x[1]));
 let nodes=0,tries=0;
 const getcap=(c,b)=>c.reduce((k,v,i)=>v?Math.min(k,Math.floor(b[i]/v)):k,1e9);
 function rec(b, sol){
   nodes++;
   const cap=C.map(c=>getcap(c,b));let i0=-1,k0=Infinity,L0=null;
   for(let i=0;i<m;i++)if(b[i]){
     const arr=rows[i].filter(([j])=>cap[j]);if(arr.reduce((s,[j,w])=>s+cap[j]*w,0)<b[i])return null;
     const g=arr.reduce((p,[j])=>p*(cap[j]+1),1); if(g<k0){k0=g;i0=i;L0=arr;}
   }
   if(i0<0)return sol;
   L0.sort((a,b)=>b[1]-a[1]);
   const tail=Array(L0.length+1).fill(0);for(let k=L0.length-1;k>=0;k--)tail[k]=tail[k+1]+L0[k][1]*cap[L0[k][0]];
   function go(k,b,sol){
    if(!b[i0])return rec(b,sol);
    if(tail[k]<b[i0])return null;
    const [j,w]=L0[k];const max=getcap(C[j],b);
    for(let h=Math.max(0,Math.ceil((b[i0]-tail[k+1])/w));h<=max;h++){
       tries++;const x=go(k+1,h?b.map((u,i)=>u-h*C[j][i]):b,h?[...sol,[j,h]]:sol);if(x)return x;
    }
    return null;
   }
   return go(0,b,sol);
 }
 const witness=rec(b,[]);return {witness,nodes,tries};
}
const want0=[[false,1,0],[false,5,12],[false,10,48],[false,50,186],[false,137,568],[false,477,1960],[false,1265,4999],[true,11,29],[false,7093,27200],[false,14489,55976],[false,31190,114735],[true,21340,72599],[false,158426,546063]];
for(let d=1;d<=13;d++){
 const v=solve(A,b.map(x=>d*x));
 if([!!v.witness,v.nodes,v.tries].join()!==want0[d-1].join())throw Error("scale "+d);
 if(v.witness){
  const Z=new Int32Array(1225);
  for(const [j,h] of v.witness)for(let k=0;k<Z.length;k++)Z[k]+=h*CC[j][k];
  if(Z.some((v,k)=>v!==d*desired[k]))throw Error("expanded scale "+d);
 }
}
```
