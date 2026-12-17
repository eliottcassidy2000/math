# A three-checkpoint guard rules out every schedule that reads only the seven-phase wheel

Extend [Shannon’s seven-phase guarded transport](https://github.com/eliottcassidy2000/math/blob/c1af9fc9f1899228051c9a75e6df590ed64e57fd/research/gilbreath-quartic-seven-phase-guarded-single-toggle-transport.md). The states are the 81 legal maximal quartic palettes. Changes add or remove one request and must satisfy both charts' overlap checks; holds impose only the current checkpoint.

## Exact cost with the short guards

| Checked at a toggle | Best cost 2 | Best cost 4 | Any other successful intercept |
|---|---:|---:|---:|
| Current checkpoint only | 336 | 16 | 0 |
| Current and next | 96 | 0 | 0 |
| Previous and current | 96 | 0 | 0 |

The cost counts all toggles on the closed seven-step walk including the seam. The shortest-cost transfer uses the min-plus product, assigning loops weight zero and toggles weight one. At intercept 1031, with only the current checkpoint checked, a minimum walk goes through request masks (128,128,0,8,8,0,0): no linear search over just one paired toggle would find it. No schedule can hold one palette for the whole lap because every fixed palette has stops.

## Three checks: no multi-lap workaround

For each of the three contiguous three-checkpoint guards that include the first new phase, form the full directed one-lap relation on phase-zero states, *including* distinct start/end states. Of the 15,015 intercepts, only 980 even pass the pointwise test that each phase has a safe palette. On every such intercept the one-lap graph admits no directed walk of length two. In particular a finite run cannot complete two aligned seven-step laps, much less repeat indefinitely. This excludes the possible indirect cycle missed by merely checking the one-lap diagonal.

The wheel period is Q=15015. For a schedule of period L, a stop at residue j mod Q can affect exactly those schedule slots congruent to j mod gcd(L,Q). If gcd(L,Q)=7, its projection is exactly the seven-phase wheel above, even when L is larger than seven. Thus no such schedule works with a three-checkpoint guard, at any intercept. Periods which also read another prime divisor of Q are **not** excluded. This is a statement about prescribed polynomial wheel traces, not the actual prime wall.

## Replay

```js
const short=()=>{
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
const d=7,R=new Uint8Array(Q);for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%7);
const B=[];
for(let b=0;b<Q;b++){
 const M=new Uint8Array(E.length);let both=127;
 for(let u=0;u<E.length;u++){for(const s of banks[u])M[u]|=R[norm(s-b)];both&=M[u];}
 if(!both)B.push([b,M]);
}
const ans=[];
for(const [h,k] of [[0,1],[0,2],[1,1]]){
 const G=Array.from({length:7},(_,p)=>Array.from({length:h+k},(_,i)=>(p+i-h+7)%7).reduce((m,i)=>m|1<<i,0));
 const hist={}, ex={}, coords={};let two=0;
 for(const [b,M] of B){
  const J=Array.from({length:7},(_,p)=>adj.map((N,v)=>N.filter(z=>!((M[z]|M[v])&(z===v?1<<p:G[p])))));
  let best=8,wit=null;
  for(let u=0;u<E.length;u++){
   if(M[u]&1)continue;
   let W=new Map([[u,[0,[u]]]]);
   for(let p=1;p<7&&W.size;p++){
    const V=new Map;
    for(const [v,[c,w]] of W)for(const z of J[p][v]){
     const d=c+(v!==z);if(d>=best||(V.get(z)?.[0]??8)<=d)continue;
     V.set(z,[d,[...w,z]]);
    }W=V;
   }
   for(const [v,[c,w]] of W)if(J[0][v].includes(u)&&c+(v!==u)<best){best=c+(v!==u);wit=w;}
  }
  if(best<8){
   hist[best]=(hist[best]??0)+1;
   if(!ex[best])ex[best]=[b,wit.map(i=>E[i])];
  }
 }
 ans.push([h,k,hist,ex]);
}return ans;
};
return replay();};
const multi=()=>{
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
const d=7,R=new Uint8Array(Q);for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%7);
const B=[];
for(let b=0;b<Q;b++){
 const M=new Uint8Array(E.length);let both=127;
 for(let u=0;u<E.length;u++){for(const s of banks[u])M[u]|=R[norm(s-b)];both&=M[u];}
 if(!both)B.push([b,M]);
}
const ans=[];
for(const [h,k] of [[0,3],[1,2],[2,1]]){
 const G=Array.from({length:7},(_,p)=>Array.from({length:h+k},(_,i)=>(p+i-h+7)%7).reduce((m,i)=>m|1<<i,0));
 const hist={},ex={};let maxTransient=0;
 for(const [b,M] of B){
  const J=Array.from({length:7},(_,p)=>adj.map((N,v)=>N.filter(z=>!((M[z]|M[v])&(z===v?1<<p:G[p])))));
  const A=E.map((_,u)=>{
   if(M[u]&1)return [];
   let W=new Set([u]);
   for(let p=1;p<=7&&W.size;p++)W=new Set([...W].flatMap(v=>J[p%7][v]));
   return [...W];
  });
  let cyc=100,ww=null;
  for(let u=0;u<E.length;u++){
   const reached=new Set([u]);let X=[[u,[u]]];
   for(let d=1;d<cyc&&X.length;d++){
    const Y=[];
    for(const [v,w] of X)for(const z of A[v]){
    if(z===u){cyc=d;ww=w.map(i=>E[i]);break;}
    if(!reached.has(z)){Y.push([z,[...w,z]]);reached.add(z);}
    }
    X=Y;
   }
  }
  hist[cyc]=(hist[cyc]??0)+1;if(!ex[cyc])ex[cyc]=[b,ww];
  if(cyc===100){
   const memo=new Map();
   const dp=u=>{if(memo.has(u))return memo.get(u);let z=0;for(const v of A[u])z=Math.max(z,1+dp(v));memo.set(u,z);return z;};
   for(let u=0;u<E.length;u++)maxTransient=Math.max(maxTransient,dp(u));
  }
 }
 ans.push([h,k,hist,ex,maxTransient]);
}return ans;
};return replay();};
if(JSON.stringify(short())!=="[[0,1,{\"2\":336,\"4\":16},{\"2\":[146,[0,0,0,0,0,128,128]],\"4\":[1031,[128,128,0,8,8,0,0]]}],[0,2,{\"2\":96},{\"2\":[281,[0,0,0,0,8,8,8]]}],[1,1,{\"2\":96},{\"2\":[281,[8,0,0,0,0,8,8]]}]]")throw Error("short-guard cost");
if(JSON.stringify(multi())!=="[[0,3,{\"100\":980},{\"100\":[56,null]},1],[1,2,{\"100\":980},{\"100\":[56,null]},1],[2,1,{\"100\":980},{\"100\":[56,null]},1]]")throw Error("multi-lap obstruction");
```
