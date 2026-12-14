# Physical Fermat phase ceiling and critical-cycle deletion packing

The [Atlas cut staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/996352445b37e7f527b6f9fbaa2a0bebfa6b16fc/abstract-concepts/fermat-phase-quotient/nested-cut-staircase.md) lower-bounds the number of additional binary columns from a few phase witnesses. Here we look at the opposite endpoint: all distinct physical slots. This is the same bank model, without repeat queries; it is not an arithmetic proof about Fermat primes.

Write a phase as the CRT-compatible pair ((i,j)in[0,1260)\times[0,64)) with (i\equiv j\pmod4), where the local clocks read (n-8). The target quotient is (\lfloor j/4\rfloor). Distance adds across the two prime banks. The exact local minima among unequal local rows by positive difference modulo 4 are:
 
| Bank prime | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| 2521 | 1211 | 1211 | 1211 | 1211 |
| 274177 | 136802 | 136758 | 136722 | 136758 |

For full phase recovery, the minimum is **1211**, attained at fixed (j) by a compatible small-bank minimizer, for example (i=2,834), (j=2). Thus the exact ceiling is **605 wrong replies**. If the full set of large slots is kept, one may delete exactly one small slot at that ceiling: raw 0. Any nonzero small slot cuts at least one of the 210 compatible critical pairs, which would drop its distance below 1211.

For quotient recovery, equal residues of (j,j') allow taking (i=i'); different residues force different (i,i') and pay at least another 1211 with all small slots. So the quotient minimum is **136802**, attained for example at (i=i'=0), (j=0, j'=28). The exact physical ceiling is **68,400 wrong replies**. The lower bound is attained by fixed-bank nearest-label decoding. The upper bound also holds adaptively: split the disagreements of the two full rows to form a single transcript reachable from either, and answer each distinct query by that transcript.

## Exact maximum of three chosen large-bank deletions at the quotient ceiling

Retain all small slots. All 64 compatible critical pairs in the large bank are the unoriented edges ({j,j+28}) on (ℚ/64), four cycles of length 16. Each omitted slot takes one unit from every critical edge it cuts. Since 136801 is needed, the supports of omitted slots on these edges must be pairwise disjoint. This translates the bank question to packing changes of a binary function around four cycles, not to unrestricted balanced cuts. The next same-residue distance is 136848, so deleting at most three slots cannot create a new same-residue failure.

Slot 0 has empty edge support. Every other physical slot has even support size at least 20 (checked directly). Four nonempty disjoint supports cannot fit in 64 edges. For three to fit, at least one must have size 20 and the rest must have size at most 24. Multiplying a raw slot by 4 rotates its phase values and hence its support, by the [large-bank dihedral dictionary](https://github.com/eliottcassidy2000/math/blob/d7c713fcfe8bfd8f3b9ee7d95b350c17b11dfc62/research/fermat_phase_large_probe_dihedral_slot_orbits_erdos_20261214.md); the replay uses the verified raw row formula directly. There are 14 size-20 rotation representatives. Filtering other size-20/22/24 slots for disjointness gives 12 candidates in total, and only two pairs pass the remaining size test. Both intersect. Thus at most two nonempty supports can be omitted. Raw **257 and 95373** have disjoint supports; together with **0** they attain three omissions.

These are *chosen* omissions, not arbitrary losses: the complete physical bank withstands one arbitrary flagged erasure plus 68,400 wrong replies for quotient (distance 136802), but not two arbitrary erasures on the same critical edge (distance falls to 136800).

## Small bank sparsification for that witness

After omitting `0,257,95373` at the large prime, the required small-bank contributions by residue difference are **0,45,81,45**, measured from 136801 and computed over all large pairs of that residue type. The first **225** raw small slots suffice. They are the shortest initial segment that meets these residue requirements, with small phases (264,722) requiring the 225th slot for their 81st difference. No optimality for arbitrary small-slot subsets is claimed. The original mandatory small slots may be added back without harm.

## Independent exact replay

The replay constructs bitsets from quadratic residues, with zero included, and checks every local row pair. Integer modular products stay exactly representable in JavaScript.

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}



function packing(M,p){
  const by=new Map(M.map(([a,b,k])=>[k,[a,b,k]]));
  const W=M.map(([a,b,k])=>[a,b,k,pop(a)+pop(b)]);
  const short=W.filter(([, , ,w])=>w>=20&&w<=24);
  const seen=new Set(), bases=[];
  for(const x of short.filter(x=>x[3]===20)){
    if(seen.has(x[2]))continue;
    bases.push(x);
    let k=x[2];do{seen.add(k);k=k*4%p;}while(k!==x[2]);
  }
  function dis(x,y){return ((x[0]&y[0])|(x[1]&y[1]))===0;}
  let cases=0, test=0, witness=null, two=null;const per=[];
  for(const x of bases){
    const pool=short.filter(y=>dis(x,y));
    if(pool.length && !two)two=[x[2],pool[0][2]];
    cases+=pool.length;per.push([x[2],pool.length]);
    for(let i=0;i<pool.length;i++)for(let j=0;j<i;j++){
      const y=pool[i],z=pool[j];if(y[3]+z[3]>44)continue;
      test++;if(dis(y,z))witness=[x[2],y[2],z[2]];
    }
  }
  return {per,cases,test,witness,two};
}
function assert(ok,why){if(!ok)throw Error(why);}
function rows(p,o,L){
 const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;
 return Array.from({length:L},(_,i)=>bits(p,o,i+8,S));
}
const P=2521,Q=274177,U=rows(P,1260,1260),V=rows(Q,128,64);
function get(row,k){return (row[k>>5]>>>(k%32))&1;}
function dist(x,y){let d=0;for(let q=0;q<x.length;q++)d+=pop(x[q]^y[q]);return d;}
const removed=[0,257,95373], need=Array(4).fill(0);
const minB=Array(4).fill(Infinity), minA=Array(4).fill(Infinity);
let nearB=Infinity, nB=0, nA=0, constantA=Array.from({length:P},(_,k)=>k);
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){
 const r=(j-i)%4,d=dist(V[i],V[j]);
 minB[r]=Math.min(minB[r],d);
 const remaining=d-removed.reduce((s,k)=>s+(get(V[i],k)^get(V[j],k)),0);
 for(const t of new Set([r,(4-r)%4]))need[t]=Math.max(need[t],136801-remaining);
 if(!r){if(d===136802){nB++;assert((j-i===28||j-i===36)&&remaining>=136801,"critical cycle");}
 else nearB=Math.min(nearB,d);}
}
assert(minB.join()==="136802,136758,136722,136758","B minimum");
assert(nB===64&&nearB===136848&&need[0]===0,"B next level");
const footprint=[];
for(let k=0;k<Q;k++){
 let a=0,b=0;
 for(let i=0;i<64;i++)if(get(V[i],k)^get(V[(i+28)%64],k)){if(i<32)a|=1<<i;else b|=1<<(i-32);}
 const w=pop(a)+pop(b);assert(k===0?w===0:w>=20&&!(w%2),"weight");
 footprint.push([a,b,k]);
}
const T=packing(footprint,Q);
assert(T.per.length===14&&T.cases===12&&T.test===2&&!T.witness&&T.two.join()==="257,95373","packing");
let prefix=0, pw=null;
for(let i=0;i<1260;i++)for(let j=i+1;j<1260;j++){
 const r=(j-i)%4,d=dist(U[i],U[j]);
 minA[r]=Math.min(minA[r],d);
 if(r===0&&d===1211){nA++;constantA=constantA.filter(k=>get(U[i],k)===get(U[j],k));}
 if(r&&need[r]){
  let rem=need[r], k=0;
  for(;rem&&k<P;k++)rem-=get(U[i],k)^get(U[j],k);
  assert(rem===0,"small prefix sufficient");
  if(k>prefix){prefix=k;pw=[i,j];}
 }
}
assert(minA.every(x=>x===1211)&&nA===210&&constantA.join()==="0","A minimum");
assert(need.join()==="0,45,81,45"&&prefix===225&&pw.join()==="264,722","A prefix");
console.log(JSON.stringify({minA,minB,nA,nB,nearB,need,prefix,pw,packing:T}));
```
