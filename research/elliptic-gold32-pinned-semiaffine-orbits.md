# The nine Gold32 incidence classes are geometric orbits

[Euler's incidence census](https://github.com/eliottcassidy2000/math/blob/4ec9e3b694d07e43a3a48f64f768da7cfc2714f8/research/euler-elliptic-gold32-optimal-plane-competitor-incidence.md) separates 90 bad residual words into nine equal classes by how many minimum-plane kernels retain them. These are **exactly the nine free orbits of the pinned semiaffine stabilizer**, not just nine equal frequency buckets. The 410 optimal planes themselves split into **40 orbits of size ten and two of size five**. This quotient retains the exceptional order-two symmetries, which a uniform division by ten would miss.

## Action and computation

Use x↦a x^(2^j)+b on F32. It preserves the Gold carrier: a Frobenius power under trace can be transferred to a coefficient; under translation of the cubic the extra terms are linear after trace. Retain only maps fixing the pinned weight-twelve word at selector 35. The 4,960 semiaffine maps give ten such elements, with orders 1,2,10,5,5,10,10,5,10,5 on the bad quotient points. In particular the action is cyclic of order ten. Transport a bad quotient word by permuting its evaluation sites, then reduce the result to the minimum of the two selectors differing by 35.

The 410 minimum-plane bad sets are distinct, so a permutation of bad words transports the plane by its set. This is also consistent with the linear dual action on planes, because a permuted word lies in the permuted kernel. The action yields:

    bad orbit representative    68  77  81 194 197 204 266 276 281
    planes containing it        60  68  62  69  79  51  57  75  53

These incidence counts distinguish the orbits. On optimal planes the involution has exactly ten fixed planes, from the two five-orbits; no nonidentity element of order five fixes a plane.

```js
const r=(()=>{const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c};
const tr=x=>{let s=x,y=x;for(let i=1;i<5;i++){y=mul(y,y);s^=y}return s};
const G=[];
for(let i=0;i<11;i++){
 let w=0;
 for(let x=0;x<32;x++){
  let y=i<5?tr(mul(1<<i,x)):i<10?tr(mul(1<<(i-5),mul(x,mul(x,x)))):1;
  w|=y<<x;
 }
 G.push(w);
}
const W=[0];for(let g of G)W.push(...W.map(x=>x^g));
const t=35,a=W[t];
const B=W.flatMap((w,i)=>i&&i!==t&&i<(i^t)&&pc(w&~a)<7?[i]:[]);
if(B.length!==90||B.some(i=>pc(W[i]&~a)!==6))throw Error("residual set");
const score=new Map(),H={};
for(let f=1;f<2048;f++)if(!(pc(f&t)&1)){
 let v=B.reduce((s,u)=>s+1-2*(pc(f&u)&1),0);
 score.set(f,v);H[v]=(H[v]||0)+1;
}
const L=[...score.keys()].filter(x=>score.get(x)===-12);
if(Math.min(...score.values())!==-12||L.length!==70)throw Error("minimum Walsh layer");
let hits=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const m=score.get(L[i]^L[j]);
 if(m===-12)throw Error("additive triple");
 if(m===-10)hits++;
}
if(hits!==410||[11,1028,11^1028].reduce((s,f)=>s+score.get(f),0)!==-34)throw Error("sharp count");

const permute=(x,map)=>map.reduce((w,i,j)=>w|(((x>>>j)&1)<<i),0);
const index=new Map(W.map((w,i)=>[w,i])),ib=new Map(B.map((r,i)=>[r,i])),G0=[];
for(let j=0;j<5;j++)for(let c=1;c<32;c++)for(let d=0;d<32;d++){
 let map=Array.from({length:32},(_,x)=>{let z=x;for(let k=0;k<j;k++)z=mul(z,z);return mul(c,z)^d;});
 if(permute(a,map)!==a)continue;G0.push(B.map(u=>{let z=index.get(permute(W[u],map));return ib.get(Math.min(z,z^35));}));
}
const E=[],badset=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(score.get(L[i]^L[j])===-10){E.push([L[i],L[j]]);badset.push(B.reduce((a,u,k)=>a+((pc(L[i]&u)%2===0&&pc(L[j]&u)%2===0)?1n<<BigInt(k):0n),0n))}
const orbit=(n,maps)=>{let S=new Set(Array.from({length:n},(_,i)=>i)),h={},classes=[];while(S.size){let x=S.values().next().value,O=new Set(maps.map(P=>P[x]));for(let r of O)S.delete(r);h[O.size]=(h[O.size]||0)+1;classes.push([...O]);}return {h,classes};};
const I=new Map(badset.map((x,i)=>[x,i]));const maps=G0.map(P=>badset.map(x=>I.get(P.reduce((s,j,i)=>s+((x>>BigInt(i)&1n)<<BigInt(j)),0n))));let BO=orbit(B.length,G0),EO=orbit(E.length,maps);
let inc=BO.classes.map(O=>[B[O[0]],badset.reduce((s,x)=>s+Number(x>>BigInt(O[0])&1n),0)]);const ord=p=>{let q=p.slice(),n=1;while(q.some((x,i)=>x!==i)){q=q.map(x=>p[x]);n++;}return n};return {order:G0.length,orders:G0.map(ord),bad:BO.h,opt:EO.h,inc};})();
if(r.order!==10||r.bad[10]!==9||r.opt[10]!==40||r.opt[5]!==2)throw Error("orbit census");
console.log(r);
```

This gives a symmetry reduction for the [named shared-waiver frontier](https://github.com/eliottcassidy2000/math/blob/0f592ed44ca1ca2aa0a14efd90b8e2390f078101/research/elliptic-gold32-optimal-plane-waiver-frontier.md) and [its six-plane threshold](https://github.com/eliottcassidy2000/math/blob/bee43441b2c3053437597733a8e1573cd0223162/research/euler-elliptic-gold32-waiver-frontier-25-27.md), while preserving exactly what a named waiver can cover. The [dyadic L-shaped tiling incidence](https://github.com/eliottcassidy2000/math/blob/f2ef5997bb33fd81365d10e375e045bc7c1d8634/research/carousel-parity-bank-rigidity-near-cube-capacity.md) and the [Paley frame torsor](https://github.com/eliottcassidy2000/math/blob/fb9727a96c3dc60636d24c0dfab503ec7680fcfb/01-canon/theorems/THM-2626-paley-borel-projective-frame-torsor-and-physical-c13-boundary.md) likewise distinguish an orbit count from the incidence it supports. This does not change the unrestricted six-erasure bound.
