# Twenty-one is the first quartic palette-schedule period with a four-checkpoint overlap

Use the single-toggle model of [Shannon's seven-phase guard scan](https://github.com/eliottcassidy2000/math/blob/c1af9fc9f1899228051c9a75e6df590ed64e57fd/research/gilbreath-quartic-seven-phase-guarded-single-toggle-transport.md) and [Euler's three-phase period eleven](https://github.com/eliottcassidy2000/math/blob/1dd25f305f7d19b5c10757c2027fb55bcc16a15e/research/gilbreath-quartic-three-checkpoint-overlap-period-eleven.md). Require both old and new palettes to avoid every stop in a contiguous four-checkpoint window containing the first new checkpoint. At a hold, require only the current palette to avoid stopping. Then **21** is the least period for some intercept, and exactly **318** full intercepts admit a 21-clock. This holds for all four placements of that window. It is not a universal-period assertion.

For the placement of one prior checkpoint, the switch phase and two following checkpoints, an example at b=58 is +66 on phases 0–4, −24 on phases 11–15, and the empty maximal palette on all other phases. Each change passes through the empty palette, so no handoff changes two requests. The two requests are an opposite pair and are never used together.

## Why period 14 needs its own test

If the schedule has length d and the wheel W=15015, a palette must avoid stopping at every checkpoint in its residue mod gcd(d,W). This follows by CRT on the physical checkpoint index. Thus d and gcd(d,W) have the same periodically repeated state restrictions, but the allowed walk can close after multiple laps of the shorter phase clock without closing after one. In particular a failed seven-clock alone does **not** exclude period 14; the replay copies the seven masks and explicitly checks the two laps.

For d<21, lengths with gcd(d,W)≤5 fail even without a handoff guard, by the [unrestricted CRT phase calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/99c1c21e4153614e1319cd07dc1883b8888e0ed5/concepts/guarded-computation/gilbreath-quartic-palette-switch-least-period-seven.md). The remaining candidate lengths are 7, 11, 13, 14, 15. At each, all four placements give zero admissible intercepts. At length 21 every placement gives 318. This distinguishes the arithmetic phase clock from the number of laps required by the palette movement graph, and is only a finite wheel claim.

## Replay

```js
const census=(()=>{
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

const result=[];
for(const d of [7,11,13,14,15,21]){
 const R=new Uint32Array(Q);for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%(d===14?7:d));
 const B=[];
 for(let b=0;b<Q;b++){
  const M=new Uint32Array(E.length);let both=(1<<d)-1;
  for(let u=0;u<E.length;u++){for(const s of banks[u])M[u]|=R[norm(s-b)];if(d===14)M[u]|=M[u]<<7;both&=M[u];}
  if(!both)B.push([b,M]);
 }
 for(const [h,k] of [[0,4],[1,3],[2,2],[3,1]]){
  const S=Array.from({length:d},(_,p)=>Array.from({length:h+k},(_,i)=>(p+i-h+d)%d).reduce((m,i)=>m|1<<i,0));
  let num=0,wit=null;
  for(const [b,M] of B){
   const next=Array.from({length:d},(_,p)=>adj.map((N,v)=>N.filter(z=>!((M[z]|M[v])&(z===v?1<<p:S[p])))));
   let found=false;
   for(let u=0;u<E.length&&!found;u++){
    if(M[u]&1)continue;
    let W=new Map([[u,[u]]]);
    for(let p=1;p<d&&W.size;p++){
     const V=new Map;
     for(const [v,w] of W)for(const z of next[p][v])if(!V.has(z))V.set(z,[...w,z]);
     W=V;
    }
    for(const [v,w] of W)if(next[0][v].includes(u)){found=true;num++;wit??=[b,w.map(i=>E[i])];break;}
   }
  }
  result.push([d,h,k,B.length,num,wit]);
 }
}
return result;
})();
if(census.map(x=>x[4]).join()!==[...Array(20).fill(0),...Array(4).fill(318)].join())throw Error("guard periods");
console.log(census);
```
