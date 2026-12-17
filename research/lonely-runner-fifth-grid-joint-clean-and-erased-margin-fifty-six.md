# One /512 bank for both sharp margins needs exactly 56 times

On the normalized fifth-grid family of 196,608 coherent lifts, two sharp guarantees are already known:

1. With no erasure, reach 41/512 using [50 normalized times](https://github.com/eliottcassidy2000/math/blob/821d18f7bbb3d652fdd737bf475704146c4bfd49/research/lonely-runner-fifth-grid-sharp-margin-fixed-bank-fifty.md).
2. After any one time is erased, reach 38/512, also using [50 normalized times](https://github.com/eliottcassidy2000/math/blob/09636b2510eb830f9457396482ded480fdb7f922/research/lonely-runner-fifth-grid-one-erasure-sharp-margin-fifty.md).

A **single bank fixed before knowing whether an erasure will occur** needs **56 times** to give both guarantees, and there are **16 optimal banks**. If a high threshold is requested only in the clean case, a one-witness lift forces its 41-time into the bank; the same lift must still retain two 38-times before any erasure. This is not the union of two independently optimized banks.

## Direct lower bound and enumeration

The literal minimal supports of size one at threshold 41 force 36 names. The size-two supports at threshold 38 force 24 names. Their union has 44 places. After these are marked, there are **twelve pairwise disjoint residual pairs**, each needing one additional read. Each pair comes from a literal named lift recorded below; its other qualifying times were already accounted for among the 44 forced names. Thus no search over smaller banks is needed for the lower bound: 44+12=56. This extends the [disjoint-support certificates](https://github.com/eliottcassidy2000/math/blob/f87a4fc466c29caf0e2e92e00957aeeca18e68f0/research/hardy-lonely-runner-fifth-grid-disjoint-margin-certificates.md) to unequal coverage demands, using the [atlas's rule that independently cheap local choices need not glue](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

At size 56 a bank must select exactly one time from each pair and no others. There are only 4096 such choices. The replay retains 100 minimal residual constraints and finds 16 valid choices, given by the bit masks 608+128i+1024j with 0≤i,j<4. Thus exactly four pair choices are free and eight are fixed. One explicit optimal bank is:

```
1, 3, 11, 15, 25, 27, 29, 39, 41, 45, 47, 51, 53, 55, 59, 69, 73, 75, 77, 81, 83, 87, 89, 99, 101, 103, 113, 117, 125, 127, 129, 131, 139, 143, 153, 157, 167, 169, 173, 175, 181, 183, 187, 197, 201, 203, 209, 211, 215, 217, 227, 231, 241, 245, 253, 255
```

The same score enumeration gives the sharp **full-grid** margin numerators for 0,1,2,3,4 lost sign pairs: **41,38,36,35,33**, respectively. The replay checks every entry and checks failure at the next integer margin, using an actual minimum-support lift. This does not compute the corresponding minimal bank sizes for two through four erasures. Without allowing common speed dilation in the time coordinate, all 128 sign pairs are necessary for each of these full-grid sharp guarantees: a lift with exactly e+1 qualifying pairs and its odd dilations force every time to be included to survive e erasures.

## Exact replay

Each disjoint-pair witness is tagged with `[residual demand, zero-based seed, 15-bit lift, threshold]`.

```js
const pack=[[[83,237],[1,1,4176,41]],[[127,239],[1,0,29710,38]],[[173,199],[1,0,10292,41]],[[1,111],[1,5,30081,38]],[[45,71],[1,5,16783,38]],[[121,211],[1,5,20410,41]],[[17,129],[1,0,31009,38]],[[51,205],[1,1,15731,41]],[[101,155],[1,1,13056,38]],[[63,255],[1,4,29922,38]],[[27,229],[1,4,21386,38]],[[77,179],[1,4,24057,41]]];
const seeds=[[127,11,15,27,100,29,84,46,51,76,73,57,40,8,24],[1,11,113,27,100,29,84,46,77,76,73,57,8,40,24],[1,117,113,27,100,29,84,46,77,76,73,57,8,40,24],[127,11,15,101,100,99,84,46,51,76,55,71,40,24,8],[127,117,15,101,100,99,84,46,51,76,55,71,40,24,8],[1,117,113,101,100,99,84,46,77,76,55,71,40,24,8]];
const bits=Array.from({length:128},(_,i)=>1n<<BigInt(i)),all=(1n<<128n)-1n;
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const times=x=>bits.flatMap((b,i)=>x&b?[2*i+1]:[]);
function find(d){
 const good=Array.from({length:512},(_,v)=>bits.reduce((m,b,i)=>{let x=v*(2*i+1)%512;return Math.min(x,512-x)>=d?m|b:m},0n));
 let out=null,best=129,total=0,minCount=0,tested=0;
 for(let j=0;j<seeds.length;j++){
  const S=seeds[j];
  function go(i,x,w){
   if(i===15){let n=pc(x);tested++;if(n<best){best=n;out={j,w,times:times(x)};minCount=0;}if(n===best)minCount++;return;}
   go(i+1,x&good[S[i]],w);go(i+1,x&good[S[i]+256],w|(1<<i));
  }go(0,all,0);
 }
 return {d,best,out,minCount,tested};
}

function G(d){
 const good=Array.from({length:512},(_,v)=>bits.reduce((m,b,i)=>{let x=v*(2*i+1)%512;return Math.min(x,512-x)>=d?m|b:m},0n));
 const map=new Map;
 for(let j=0;j<seeds.length;j++){
  function go(i,x,w){if(i===15){map.set(x,[j,w]);return;}for(let b=0;b<2;b++)go(i+1,x&good[seeds[j][i]+256*b],w|(b<<i));}
  go(0,all,0);
 }
 return {good,map};
}
const A=G(41),B=G(38),M=[[41,1,A],[38,2,B]];
const F=M.reduce((v,[d,q,{map}])=>[...map.keys()].reduce((v,x)=>pc(x)===q?v|x:v,v),0n);
const bit=t=>bits[(t-1)/2],mask=T=>T.reduce((m,t)=>m|bit(t),0n);
let W=F;
for(const [T,[q,j,w,d]] of pack){
 const g=d===41?A.good:B.good;let x=all;for(let i=0;i<15;i++)x&=g[seeds[j][i]+256*(w>>i&1)];
 const y=mask(T),h=(d===41?1:2)-pc(x&F);if((x&~F)!==y||h!==1||W&y)throw Error("packing");W|=y;
}
const X=new Map;
for(const [d,q,{map}] of M)for(const x of map.keys()){const y=x&~F,h=q-pc(x&F);if(h>(X.get(y)??0))X.set(y,h);}
const R=[];
for(const [x,h] of [...X].sort((a,b)=>pc(a[0])-pc(b[0])||b[1]-a[1]))if(!R.some(([u,z])=>h<=z&&(x&u)===u))R.push([x,h]);
const sol=[];
for(let w=0;w<(1<<pack.length);w++){
 const y=pack.reduce((s,[T],j)=>s|bit(T[w>>j&1]),0n);
 if(R.every(([x,h])=>pc(x&y)>=h))sol.push([w,times(F|y)]);
}
if(pc(F)!==44||pack.length!==12||R.length!==100||sol.length!==16)throw Error("shape");
const expect=[];for(let j=0;j<4;j++)for(let i=0;i<4;i++)expect.push(608+128*i+1024*j);
if(sol.map(x=>x[0]).join()!==expect.join())throw Error("optimal banks");
const best=new Set(sol[0][1]);if(best.size!==56)throw Error("size");
for(const [d,q,{map}] of M){let bank=0n;for(const t of best)bank|=bit(t);
 for(const x of map.keys())if(pc(x&bank)<q)throw Error("miss "+d);
}
const qTable=[41,38,36,35,33];
for(let e=0;e<qTable.length;e++){
 const d=qTable[e],q=e+1;
 if(find(d).best<q||find(d+1).best>=q)throw Error("erasure margin "+e);
}
```

This concerns the specified normalized nine-mover family and the physical /512 grid, not a guarantee for arbitrary speeds or a solution of Lonely Runner.
