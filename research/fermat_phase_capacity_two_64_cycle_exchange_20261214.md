# Three optimal Fermat omission witnesses lie on one exact exchange cycle

Local prime 274177, 68,359 wrong replies plus one flagged erasure, six nonconstant omissions. The constant slot 0 is discarded independently. Join two banks if one replaces at most two of those six omissions. The component containing the published Gauss and Weil witnesses is **exactly a 64-cycle**, and contains the independent Ramanujan witness. Every vertex in this component is isolated if only one replacement is allowed. This does not classify other components.

The starting [fixed-core completion](https://github.com/eliottcassidy2000/math/blob/ae653f3651941c0b168ea7422e39c9e745b78504/research/fermat_phase_capacity_two_exact_six_omissions_20261214.md) is one edge of the cycle. Use the same critical lag-14 cut capacity two and the certified gap of 36 to the next lag. A six-set passing the critical test has the required distance across all pairs, and is optimal by the [seven-nonconstant obstruction](https://github.com/eliottcassidy2000/math/commit/67d19f8f90cb7bc2cd3367bdaacc2a618152d0bb).

## A pair packet and a three-packet window

Let P_0 = {166862,175224}, P_j = 1024^j P_0 mod 274177, and R_j = P_j ∪ P_(j+1) ∪ P_(j+2) with indices modulo 64. These packets are disjoint, together cover 128 slots, and avoid all twelve marked slots. Each raw slot in their union belongs to exactly three banks in the component. R_0 is Gauss's witness, R_(-1) is Weil's, and R_49 is [Ramanujan's](https://github.com/eliottcassidy2000/math/blob/250fdb2d3151e69a38d555299f65690bdbfcf8f9/research/ramanujan_fermat_lag14_independent_hole_witnesses_20261214.md).

The local column depends on `(2+2^19 4^i k)^2−2` modulo the prime, tested for being a square (zero included). Consequently multiplying k by 1024 = 4^5 rotates the entire phase word by five; this shift commutes with lag 14 and preserves feasibility. Although that multiplication need not preserve the named protected bank globally, the entire 128-slot packet union avoids it. To exclude all other neighbors, it suffices to scan the seed with no protected-slot exclusions, and conjugate by the rotation. This is why a local census certifies the whole component.

## Exact seed census

There are 15 ways to retain four of the seed's slots. Form bitsets for edges already used once or twice. Candidates avoid the saturated edges; jointly their overlap must also avoid the edges already used once. Across all 15 scans the seed is recovered 15 times, and the only two other six-sets are R_1 and R_(-1), each recovered once. Any one-replacement rival would also occur in one of these scans, but R_1 and R_(-1) each replace exactly two. The exact global component is therefore the cyclic sliding-window graph, not a graph of matroid basis exchanges. In particular the two adjacent six-sets violate ordinary single-element basis exchange.

## JavaScript replay

```js
const p=274177; function pow(a,n,p){let z=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z}
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const cols=new Uint32Array(2*p),bits=(k,i)=>cols[2*k+(i>>>5)]>>>(i%32)&1;
for(let i=0;i<64;i++){const n=i+8,a=pow(2,pow(2,n-1,128),p),C=pow(2,2*n+3,p),F=(a*a+1)%p;for(let k=0,x=(a+1)%p;k<p;k++){if(sq[(x*x%p-F+p)%p])cols[2*k+(i>>>5)]|=1<<(i%32);x+=C;if(x>=p)x-=p;}}

const X=new Uint32Array(p),Y=new Uint32Array(p),J=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026], K=new Set(J);
for(let k=0;k<p;k++){const a=cols[2*k],b=cols[2*k+1];X[k]=a^(a>>>14|b<<18);Y[k]=b^(b>>>14|a<<18);}
function assert(t){if(!t)throw Error("certificate");}
function order(A){return A.slice().sort((a,b)=>a-b);}
const s=1024, seed=[166862,175224],P=[seed];
for(let j=1;j<64;j++)P.push(P[j-1].map(k=>k*s%p));
assert(P[63].map(k=>k*s%p).join()===seed.join());
assert(new Set(P.flat()).size===128&&P.flat().every(k=>!K.has(k)));
const R=i=>order([...P[(i+64)%64],...P[(i+65)%64],...P[(i+66)%64]]);
const A=R(0),B=R(1),C=R(-1);assert(A.join()==="54417,65077,77129,117618,166862,175224");
assert(R(49).join()==="43806,65792,78287,106204,178804,197643");
for(let i=0;i<64;i++)for(let k=0;k<p;k++)assert(bits(k*s%p,i)===bits(k,(i+5)%64));
const answers=[],opts=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
 const core=A.filter((_,l)=>l!==i&&l!==j);let a=0,b=0,x=0,y=0;
 for(const k of core){const u=X[k],v=Y[k];assert(!(x&u)&&!(y&v));x|=a&u;y|=b&v;a|=u;b|=v;}
 const L=[];for(let k=1;k<p;k++)if(!(x&X[k])&&!(y&Y[k])&&!core.includes(k))L.push(k);
 let valid=0;for(let h=0;h<L.length;h++)for(let t=h+1;t<L.length;t++){const u=L[h],v=L[t];if(!(a&X[u]&X[v])&&!(b&Y[u]&Y[v])){valid++;const T=order([...core,u,v]);answers.push(T.join());}}
 opts.push([i,j,L.length,valid]);
}
const D=[...new Set(answers)].sort();assert(JSON.stringify(D)===JSON.stringify([A.join(),B.join(),C.join()].sort()));
assert(answers.length===17);
return {A,B,C,opts,union:128};

```
