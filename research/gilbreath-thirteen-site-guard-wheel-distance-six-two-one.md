# The fully guarded templates lose fault tolerance as the wheel grows

For each of the [four thirteen-site patterns on the 6/12 gap alphabet](https://github.com/eliottcassidy2000/math/blob/6e4e151f0e9400ed16f65e39a963449192557972/research/fermat-gilbreath-thirteen-site-guard-tail-reverses-at-1427.md), take only CRT phases in which all marks avoid zero modulo the wheel primes and every skipped even site is guarded. A report is the starting residue at one prime. The target is the **template label**, not the entire CRT phase. The minimum Hamming distance *between different labels* is:

| Largest wheel prime | Minimum distance | Optimal full-report guarantees |
|---:|---:|---|
| 43 | 6 | Two wrong reports, or five erasures |
| 47 | 2 | One erasure, but not one wrong report |
| 53 and above | 1 | No uniform tolerance of even one erasure |

In every case an authentic residue mod 7 identifies the label by itself. Larger wheels increase the supply of fully guarded phases, but those new words can make template identification less stable. This is different from both the [raw count](https://github.com/eliottcassidy2000/math/blob/29ab7219bf88d334db87ce0a8020f0ee7624a440/research/littlewood-gilbreath-thirteen-site-guard-raw-versus-conditioned.md) and the conditional phase fraction. It is not a statement about the occurrence of these gaps on actual primes.

## How the collision is paid for

The mod-7 admissible sets are the singletons 5,6,3,4 in the order of the four masks below. For any pair other than the two middle patterns, the marked-admissible sets are disjoint at all five primes 5,7,11,13,17. Only the middle pair can come within four reads. Those templates differ by replacing mark 60 with mark 36. Each then **guards the other missing mark at 7**: 36+6 and 60+3 are both multiples of 7. This is why a pair of clean phases that differ *only at 7* can exist without conflicting over a mark at any shared prime.

Outside 7 a shared residue must avoid the union of the two marked sets. Start from the union of the remaining requirements after the respective guards at 7. At each further prime remove the subset of holes guarded by the chosen common admissible residue. The exact nonempty-mask census through 47 contains no complete guard; at 53 the zero mask appears. A witnessing shared vector, at increasing primes other than 7 through 53, is

    (1,1,2,7,4,3,1,5,6,15,3,1,10,1,43).

Use 6 or 3 at 7. This literal distance-one pair extends by identical marked-admissible residues at any larger prime: the union occupies at most 14 residue classes, and no earlier guard is undone.

At 47 allowing one additional differing prime gives a complete pair exactly when that prime is one of **31, 37, 41, 43, 47**. For a candidate prime p, choose a residue separately admissible to each template at p. Remove its guards separately, then take the union of the two remaining requirements and use the same common-residue replay at every other prime. Equivalently, precompute the common leftover masks with p omitted and test disjointness from the requirements after the two guards. This is an exact test without listing every fully guarded phase at 47.

At 43 the four phase sets have sizes 2,205 / 5,386 / 5,386 / 2,205. List them by a memoized cover recursion. The six pairwise distances in lexicographic pair order are **9, 8, 9, 6, 8, 9**. These are minima across the two phase sets, not distances between selected typical witnesses. Standard error balls give the full-report guarantees in the table. In particular even an adaptive reader querying distinct primes cannot get around the middle-label ambiguity under one error at 47 or an erased mod-7 report at 53, since the entire corrupted report can already coincide.

## Exact replay

```js

const T=[[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90,96],[0,6,12,24,30,36,42,54,66,72,84,90,96],[0,6,12,18,30,36,42,48,60,72,78,90,96]],P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const H=Array.from({length:47},(_,i)=>2+2*i);
const M=fn=>H.reduce((m,x,i)=>fn(x)?m|(1n<<BigInt(i)):m,0n);
const choice=(p,A)=>Array.from({length:p},(_,r)=>r).filter(r=>A.every(x=>(x+r)%p));
const PP=P.filter(p=>p<=43),h=H;
function words(T0){
 const O=PP.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>T0.every(x=>(x+r)%p)).map(r=>[r,M(x=>(x+r)%p===0)]));
 const B=PP.map(()=>new Map());
 function can(j,m){if(j===PP.length)return m===0n;let r=B[j].get(m);if(r!==undefined)return r;r=O[j].some(([_,b])=>can(j+1,m&~b));B[j].set(m,r);return r;}
 const A=[];function it(j,m,w){if(!can(j,m))return;if(j===PP.length){A.push(w);return;}for(const [r,b] of O[j])it(j+1,m&~b,[...w,r]);}
 it(0,M(x=>!T0.includes(x)),[]);return A;
}
const R=T.map(words), table=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
 let dmin=PP.length;
 for(const a of R[i])for(const b of R[j]){
  let d=0;for(let k=0;k<PP.length&&d<dmin;k++)d+=+(a[k]!==b[k]);if(d<dmin)dmin=d;
 }
 table.push(dmin);
}
if(table.join()!=="9,8,9,6,8,9"||R.map(a=>a.length).join()!=="2205,5386,5386,2205")throw Error("43 distance");
const U=[...new Set(T[1].concat(T[2]))];
const G1=M(x=>!T[1].includes(x)&&(6+x)%7),G2=M(x=>!T[2].includes(x)&&(3+x)%7);
function common(z,skip){
 let C=new Set([G1|G2]);
 for(const p of P.filter(p=>p<=z&&p!==7&&p!==skip)){
  const B=choice(p,U).map(r=>M(x=>(x+r)%p===0));const D=new Set();
  for(const v of C)for(const b of B)D.add(v&~b);
  C=D;
 }return C;
}
if(common(47,0).has(0n)||!common(53,0).has(0n))throw Error("distance one");
const extra=[];
for(const p of P.filter(p=>p<=47&&p!==7)){
 const D=common(47,p),A=choice(p,T[1]).map(r=>[r,G1&~M(x=>(x+r)%p===0)]),B=choice(p,T[2]).map(r=>[r,G2&~M(x=>(x+r)%p===0)]);
 let found=false;
 test:for(const [r,a] of A)for(const [s,b] of B)if(r!==s){
  const needed=a|b;
  for(const m of D)if(!(m&needed)){found=true;break test;}
 }
 if(found)extra.push(p);
}
if(extra.join()!=="31,37,41,43,47")throw Error("distance two");
const ps=P.filter(p=>p!==7),rz=[1,1,2,7,4,3,1,5,6,15,3,1,10,1,43];
for(const j of [1,2]){
 const a=new Map(ps.map((p,i)=>[p,rz[i]]));a.set(7,j===1?6:3);
 if(T[j].some(x=>P.some(p=>(x+a.get(p))%p===0)))throw Error("marked site");
 if(H.some(x=>!T[j].includes(x)&&P.every(p=>(x+a.get(p))%p)))throw Error("unguarded");
}

```
