# Exact order-21 conductors on the minimum 490-row septenary pools

The [four minimum odd-capable pools of 490 rows](https://github.com/eliottcassidy2000/math/blob/2ff422cb0821c785f43674a54d5d931ec54de27b/research/septenary39-minimum-eight-lift-pool-odd-scale-490.md) admit odd positive scales eventually. Within those same pools, requiring invariance under the Singer normalizer of order 21 gives the following exact first scale in each residue class.

| Pool masks | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 17, 34 | 8 | 73 | 26 | 75 | 12 | 69 | 30 | 71 |
| 80, 96 | 8 | 73 | 50 | 59 | 12 | 69 | 54 | 55 |

Each pool has an eightfold lift, so these are complete residue descriptions. The first odd scale is 69 on the first pair and **55** on the second; their exact conductors (every scale thereafter, with the preceding scale missing) are **68** and **66** respectively. This quantifies the cost of restricting to these minimum carriers: order-21 symmetry [without the carrier restriction works at every scale from three](https://github.com/eliottcassidy2000/math/blob/5a24d6c29418f50290fbbcd25c100048c235313e/research/septenary39-singer-normalizer-all-scales-from-three.md). Both results allow repeats. Neither resolves asymmetric scale one or proves a lower bound for scale 55 under a weaker symmetry requirement.

One scale-55 witness on pool 80, as subgroup orbit representative:multiplicity:
```text
1234567:6 1234657:5 1237564:6 1256437:5 1257634:4 1267354:8 1345267:4 1347562:14 1367452:13 1425736:5 1425763:5 1452367:11 1475236:2 1523674:3 1725634:17 2135647:7 2135674:4 2136547:1 2143576:11 2175634:4 2431576:9 2574631:4 3215647:8 3756124:11
```

## Exactness of the exhaustion

Each pool has 30 normalizer orbits. The verified ranks are 25,25,24,24. Numerical elimination only proposes a rational affine parametrization, represented with one integer denominator. Every base and kernel vector is checked by exact multiplication against all 1,225 cells. The free-coordinate identity and independent mod-101 rank calculation prove this parametrizes the whole affine solution space. Thus the remaining enumeration is entirely integral: a free coefficient cannot exceed the smallest residual cell-demand ratio among its orbit's positive entries. For each possible choice maintain exact lower and upper bounds for every pivot coefficient after the remaining free choices. Integral nonnegative leaves give witnesses, also checked in all cells. Finite enumeration up to 75 is enough because adding an existing invariant eightfold lift preserves feasibility.

## Replay

Use the [minimum carrier census](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) through the carrier assertion and the [490-row odd-pool replay](https://github.com/eliottcassidy2000/math/blob/2ff422cb0821c785f43674a54d5d931ec54de27b/research/septenary39-minimum-eight-lift-pool-odd-scale-490.md) through the definition of `L`, then append:

```js
const VV=(a,b,c)=>V.map(x=>(x&1?a:0)^(x&2?b:0)^(x&4?c:0));
const gens=[VV(2,4,3),VV(1,4,6)], H=[V], hv=new Set([V.join()]);
for(const h of H)for(const g of gens){const q=h.map(x=>g[x-1]),k=q.join();if(!hv.has(k)){H.push(q);hv.add(k);}}
if(H.length!==21)throw Error("group");
const HA=H.map(g=>[V.map(x=>g.indexOf(x)+1),V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))))]);
const seen21=new Set(),O21=[],ids=[];
for(let i=0;i<perms.length;i++)if(!seen21.has(i)){const Q=[...new Set(HA.map(g=>lookup.get(act(perms[i],g).join(""))))];for(const j of Q)seen21.add(j);O21.push(Q);ids.push(perms[i].join(""));}
const A21=O21.map(Q=>{const z=new Uint8Array(1225);Q.forEach(i=>cells(perms[i]).forEach(k=>z[k]++));return [Q.length,Array.from(z)]});
const expect={17:[8,73,26,75,12,69,30,71],34:[8,73,26,75,12,69,30,71],80:[8,73,50,59,12,69,54,55],96:[8,73,50,59,12,69,54,55]};
function rank101(A){
 const p=101,R=A.map(x=>x.slice());let h=0;
 for(let j=0;j<R[0].length;j++){
  const k=R.findIndex((v,i)=>i>=h&&v[j]);if(k<0)continue;
  [R[h],R[k]]=[R[k],R[h]];let u=1;while(u*R[h][j]%p!==1)u++;
  for(let i=h+1;i<R.length;i++)if(R[i][j]){const a=R[i][j]*u%p;for(let l=j;l<R[i].length;l++)R[i][l]=(R[i][l]-a*R[h][l]%p+p)%p;}
  h++;
 }
 return h;
}
function checkPool(d7,X7,U,mask) {
function param(U){
const n=U.length,A=d7.map((a,i)=>[...U.map(j=>X7[j][1][i]),a]);let h=0;const piv=[];
const cap=U.map(j=>X7[j][1].reduce((s,v,i)=>v?Math.min(s,d7[i]/v):s,1e9));
const order=U.map((_,j)=>j).sort((i,j)=>cap[j]-cap[i]||i-j);
for(const j of order){
 let k=h;for(let i=h;i<A.length;i++)if(Math.abs(A[i][j])>Math.abs(A[k][j]))k=i;
 if(Math.abs(A[k][j])<1e-8)continue;
 [A[h],A[k]]=[A[k],A[h]];const t=A[h][j];A[h]=A[h].map(x=>x/t);
 for(let i=0;i<A.length;i++)if(i!==h&&Math.abs(A[i][j])>1e-10){const u=A[i][j];A[i]=A[i].map((x,l)=>x-u*A[h][l]);}
 piv.push(j);h++;
}
const F=order.filter(j=>!piv.includes(j)).reverse();
let scale=1;while(scale<=4096&&!A.slice(0,h).every(r=>[...F,n].every(j=>Math.abs(scale*r[j]-Math.round(scale*r[j]))<1e-6)))scale++;
if(scale>4096)throw Error("large denom");
const base=Array(n).fill(0),M=F.map(j=>Array(n).fill(0));
for(let k=0;k<h;k++){base[piv[k]]=Math.round(scale*A[k][n]);F.forEach((j,l)=>M[l][piv[k]]=-Math.round(scale*A[k][j]));}F.forEach((j,l)=>M[l][j]=scale);
for(let i=0;i<d7.length;i++){const s=U.map(j=>X7[j][1][i]);if(s.reduce((z,x,j)=>z+x*base[j],0)!==scale*d7[i])throw Error("bad base");for(const v of M)if(s.reduce((z,x,j)=>z+x*v[j],0))throw Error("bad kernel");}
return {piv,F,base,M,scale,cap};
}
function trial(U,P,t){
 const {scale,base,M,F,piv}=P,n=U.length, K0=U.map(j=>X7[j][1].reduce((s,v,i)=>v?Math.min(s,Math.floor(t*d7[i]/v)):s,1e9)),hi=K0.map(x=>x*scale);
 const R=base.map(x=>x*t), K=F.map(j=>K0[j]), m=F.length, sol=Array(m).fill(0);let calls=0;
 const L=Array.from({length:m+1},()=>Array(n).fill(0)),H=L.map(x=>x.slice());
 for(let i=m-1;i>=0;i--)for(let j=0;j<n;j++){const z=M[i][j]*K[i];L[i][j]=L[i+1][j]+Math.min(0,z);H[i][j]=H[i+1][j]+Math.max(0,z);}
 const pertinent=piv.filter(j=>base[j]<0||M.some(v=>v[j]<0)||base[j]*t+H[0][j]>hi[j]||base[j]%scale||M.some(v=>v[j]%scale));
 function f(i){
  calls++;if(i===m)return pertinent.every(j=>R[j]>=0&&R[j]<=hi[j]&&R[j]%scale===0);
  let a=0,b=K[i];
  for(const j of pertinent){
   const u=M[i][j],l=-R[j]-H[i+1][j],h=hi[j]-R[j]-L[i+1][j];
   if(u>0){a=Math.max(a,Math.ceil(l/u));b=Math.min(b,Math.floor(h/u));}
   else if(u<0){a=Math.max(a,Math.ceil(h/u));b=Math.min(b,Math.floor(l/u));}
   else if(l>0||h<0)return false;
   if(a>b)return false;
  }
  for(let k=a;k<=b;k++){
   for(const j of pertinent)R[j]+=k*M[i][j];sol[i]=k;
   const ok=f(i+1);
   for(const j of pertinent)R[j]-=k*M[i][j];if(ok)return true;
  }
  return false;
 }
 const ok=f(0),w=ok?U.map((_,j)=>(base[j]*t+sol.reduce((z,k,l)=>z+k*M[l][j],0))/scale):null;
 if(ok&&w.some(x=>x<0||!Number.isInteger(x)))throw Error("invalid weights");
 return {ok,w,calls};
}
 const P=param(U), C=Array(8).fill(0);
 if(rank101(d7.map((_,j)=>U.map(i=>X7[i][1][j])))!==P.piv.length)throw Error("rank");
 for(let t=1;t<=75;t++)if(!C[t%8]){
   const o=trial(U,P,t);if(!o.ok)continue;
   if(d7.some((a,j)=>U.reduce((s,k,i)=>s+X7[k][1][j]*o.w[i],0)!==t*a))throw Error("full check");
   C[t%8]=t;
 }
 if(C.join()!==expect[mask].join())throw Error(JSON.stringify({mask,C}));
}
for(const a of L.filter(a=>expect[a.mask])){
 const U=O21.map((Q,j)=>a.U.includes(orbit7[Q[0]])?j:-1).filter(j=>j>=0);
 if(U.length!==30||U.reduce((r,j)=>r+A21[j][0],0)!==490)throw Error("pool");
 checkPool(Array.from(desired),A21,U,a.mask);
}
```
