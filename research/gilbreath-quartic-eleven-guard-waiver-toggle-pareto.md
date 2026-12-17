# The eleven-wheel waiver and toggle optima never trade off

Fix the eleven-phase polynomial projection and the four-checkpoint overlap spanning p−1,…,p+2. A waiver allows a physical single-request toggle to violate overlap; the incoming palette must still be clear at p. The [waiver census](https://github.com/eliottcassidy2000/math/commit/11c9a2a6922985d9c5ca035abc301aa6203f8e1c) minimizes waivers, leaving open whether a long route is needed to attain that minimum. The exact Pareto frontier at each intercept, with costs (toggles, waivers), is:

| Frontier | Intercepts | First intercept |
|---|---:|---:|
| No closed route despite pointwise safety | 28 | 56 |
| (2,1) only | 672 | 86 |
| (4,2) only | 28 | 1031 |
| (4,3) only | 28 | 2006 |

In particular the same closed route simultaneously minimizes both costs at every feasible intercept. There is no intercept where adding a fifth or later toggle buys a smaller waiver budget. This sharpens minimum waiver counts without asserting any retiming equivalence once waivers are allowed. The other 14,259 phases have a common stop and fail already without the handoff constraint.

The replay uses the named 81-state graph and records, at each of eleven layers, the least waiver count for every current state and every possible number of toggles. It then closes the walk to the same starting mask and takes the nondominated pairs. A hold has cost (0,0); a legal unguarded toggle costs (1,0) if it happens to satisfy the complete guard, and (1,1) otherwise. Source safety comes from the preceding layer and target safety is required at the current layer. The wraparound transition is included.

```js
const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15));
const banks=E.map(e=>shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]));
const adj=E.map((e,i)=>E.map((x,j)=>[x^e,j]).filter(([x])=>x===0||(x&(x-1))===0).map(x=>x[1]));

const d=11,R=new Uint16Array(Q);
for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%d);
const U=(1<<d)-1,B=[];
for(let b=0;b<Q;b++){const M=banks.map(B=>B.reduce((m,s)=>m|R[norm(s-b)],0)); if(!M.reduce((x,y)=>x&y,U))B.push([b,M]);}

const hist={},ex={};
for(const [b,M] of B){
 const G=Array.from({length:d},(_,p)=>[p-1,p,p+1,p+2].reduce((s,v)=>s|1<<((v+d)%d),0));
 const N=Array.from({length:d},(_,p)=>adj.map((L,v)=>L.filter(z=>!(M[z]>>p&1)).map(z=>[z,v===z?0:1,v===z||!((M[v]|M[z])&G[p])?0:1])));
 const best=Array(12).fill(Infinity);
 for(let u=0;u<81;u++){
 if(M[u]&1)continue;
 let X=new Float64Array(81*12);X.fill(Infinity);X[u*12]=0;
 for(let k=1;k<=d;k++){
  const Y=new Float64Array(81*12);Y.fill(Infinity);
  for(let v=0;v<81;v++)for(let t=0;t<k;t++){
    const w=X[v*12+t];if(!Number.isFinite(w))continue;
    for(const [z,c,e] of N[k%d][v]){const i=z*12+t+c;Y[i]=Math.min(Y[i],w+e);}
  }X=Y;
 }
 for(let t=0;t<=d;t++)best[t]=Math.min(best[t],X[u*12+t]);
 }
 const P=best.flatMap((w,t)=>Number.isFinite(w)&&best.slice(0,t).every(x=>x>w)?[[t,w]]:[]),k=JSON.stringify(P);
 hist[k]=(hist[k]??0)+1;ex[k]??=b;
}
return {hist,ex};};const z=replay(); if(JSON.stringify(z)!=="{\"hist\":{\"[]\":28,\"[[2,1]]\":672,\"[[4,2]]\":28,\"[[4,3]]\":28},\"ex\":{\"[]\":56,\"[[2,1]]\":86,\"[[4,2]]\":1031,\"[[4,3]]\":2006}}")throw Error("Pareto census");
```
