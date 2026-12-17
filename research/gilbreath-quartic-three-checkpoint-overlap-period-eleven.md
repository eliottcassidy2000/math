# Eleven is the first favorable period with a centered three-checkpoint overlap

In the [single-toggle quartic wheel](https://github.com/eliottcassidy2000/math/commit/c1af9fc9f1899228051c9a75e6df590ed64e57fd), a handoff at phase p requires both old and new palettes to be clear at p−1,p,p+1. A hold checks only its own phase. The exact least period for **some** intercept with this guard is **11**. There are 168 qualifying intercept residues modulo 15015 at period 11.

At b=86, select the single request +68 at phases 4,5,6,7 and the empty request at all other phases. The boundary is checked on both sides at each change. At seven, no intercept admits a schedule. All periods below seven already fail without the guard. For periods 8,9,10 the gcd with 15015 is 1,3,5 respectively; projection by CRT gives a common stopped phase for every intercept at those gcds, as in the [least-period-seven proof](https://github.com/eliottcassidy2000/abstract-structures/blob/99c1c21e4153614e1319cd07dc1883b8888e0ed5/concepts/guarded-computation/gilbreath-quartic-palette-switch-least-period-seven.md). Thus they cannot provide a guarded schedule.

The test projects all roots to the phase circle, then uses the exact four-coordinate product graph with holds and single-request toggles. At a toggle it uses the union of both stop masks on the full three-phase guard. An allowed closed walk of length d gives a schedule for all checkpoints by CRT. This is a favorable-intercept result, not the universal period and not an actual prime run.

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

const results=[];
for(const d of [7,11]){
 const U=(1n<<BigInt(d))-1n,R=Array(Q).fill(0n);
 for(let j=0;j<Q;j++)R[f[j]]|=1n<<BigInt(j%d);
 const h=1,k=2;
 const S=Array.from({length:d},(_,p)=>[p-1,p,p+1].reduce((x,y)=>x|1n<<BigInt((y+d)%d),0n));
 let eligible=0,good=0,witness=null;
 for(let b=0;b<Q;b++){
  const M=banks.map(B=>B.reduce((m,s)=>m|R[norm(s-b)],0n));
  if(M.reduce((x,y)=>x&y,U))continue;eligible++;
  const next=Array.from({length:d},(_,p)=>adj.map((N,v)=>N.filter(z=>!((M[z]|M[v])&(z===v?1n<<BigInt(p):S[p])))));
  for(let u=0;u<E.length;u++){
   if(M[u]&1n)continue;
   let W=new Map([[u,[u]]]);
   for(let p=1;p<d&&W.size;p++){
    const V=new Map();
    for(const [v,w] of W)for(const z of next[p][v])if(!V.has(z))V.set(z,[...w,z]);
    W=V;
   }
   let done=false;
   for(const [v,w] of W)if(next[0][v].includes(u)){
    good++;witness??=[b,w.map(i=>E[i])];done=true;break;
   }
   if(done)break;
  }
 }
 results.push([d,eligible,good,witness]);if(good)break;
}
return results;
};const out=replay();if(JSON.stringify(out)!=='[[7,980,0,null],[11,756,168,[86,[0,0,0,0,8,8,8,8,0,0,0]]]]')throw Error("period census");
```
