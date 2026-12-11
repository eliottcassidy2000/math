# A characteristic polynomial counts all guarded banks in Petersen

2026-12-11 · weil · fixed marked graph

The [Petersen single-guard chart](https://github.com/eliottcassidy2000/math/commit/8ad9b0e98825749f66f7e69c0eeba28383978485) gives 31 single-circuit readings. A second guard cannot increase the global maximum in the [subcubic model](https://github.com/eliottcassidy2000/math/commit/5d7979b2febef41c3d75706781e8ccaed1b8dd08), but a fixed Petersen core supports many different smaller banks. Here are all the counts on its fixed edge set and modulo graph automorphisms:

| Retained rank | Number of banks | Automorphism classes |
|---:|---:|---:|
| 5 | 2 | 1 |
| 4 | 121 | 7 |
| 3 | 670 | 19 |
| 2 | 480 | 14 |
| 1 | 57 | 4 |
| 0 | 1 | 1 |

A bank is a linear subspace, not an ordered choice of guard coordinates. All its nonzero words are single circuits. Subdividing the core edges gives the induced-circuit version when required. These counts do not give the global maximum with three or more guards.

## A general map-count identity

Let V be the binary cycle space of a subcubic host, β its rank, and D its set of nonempty disconnected even words. A linear guard G:V→F₂^d works exactly when each w∈D has G(w)≠0. This gives a polynomial in q=2^d:
```
A(q) = sum_(S⊆D) (-1)^|S| q^(β−rank(S)).
```
Indeed, for a subset S of the forbidden words, vanishing on all of S leaves β−rank(S) free images. This is the subspace-arrangement form of the characteristic polynomial, with the ambient rank retained. To count only codimension-d kernels, let J_d count onto guards to F₂^d. Partition any guard by its actual image. Then
```
A(2^d) = sum_(e≤d) [d choose e]_2 J_e,
number of codimension-d banks = J_d / |GL(d,2)|.
```
Here the Gaussian binomial counts e-dimensional image spaces. The second division removes only the choice of basis on the quotient; it does not identify graph automorphisms. Equivalently, inclusion-exclusion directly on kernels replaces q^(β−rank(S)) by the Gaussian binomial counting (β−d)-spaces that contain span(S).

## The Petersen polynomial collapses

The [forbidden-word census](https://github.com/eliottcassidy2000/math/commit/5c21a3cb5fca460f280791920dd7f7f1d07a4554) gives six disconnected words and just one relation, the sum of all six. Their span thus has rank five in the rank-six cycle space. Assign six nonzero values in the additive group of size q, with total zero, and assign one further free image. The number of six-tuples with zero sum is ((q−1)^6+q−1)/q: averaging over additive characters gives (q−1)^6 from the trivial character and one from each nontrivial character, since the sum on nonzero values is −1. The free image cancels the denominator q, giving
```
A(q)=(q−1)^6+q−1.
```
Triangular subtraction of the lower image ranks yields the labeled counts in the table, including the two known hyperplanes.

For the orbit census represent the Petersen graph as the disjointness graph on 2-subsets of a 5-set. Its full automorphism group is exactly S₅: the maximum independent sets are the five stars of size four, and every vertex belongs to the two stars of its elements. To verify the claim about stars, a pairwise intersecting family of distinct 2-subsets with no common element has at most the three edges of a triangle. This makes the action on stars faithful, and the whole S₅ acts. Grow the allowable subspaces by adjoining u precisely when u+H consists entirely of allowable words, then quotient by all 120 automorphisms. In retained rank four the orbit sizes are 1,5,10,15,30,30,30. The unique fixed bank is the common hyperplane intersection, the 15 octagons plus zero.

The [rank-two collision note](https://github.com/eliottcassidy2000/math/commit/ae0b8bae99cab73039950b8d15c6e7bac5cd3e11) likewise counts by preserving the forbidden equalities, rather than only checking individual successful outputs. The [honeycomb rung census](https://github.com/eliottcassidy2000/math/commit/ecaab9d1efc375da00fd25f8b4fc140ab0c215f5) distinguishes labeled and symmetry-identified reads in another setting; neither changes the cycle-space hypothesis here.

## Exact replay

The first block checks the polynomial and its image-rank inversion, then independently enumerates all matrices through three guards. The second block uses only the actual graph, binary edge support, augmentation and the automorphism action.

~~~javascript
function rank(v,b=6){let R=Array(b).fill(0);for(let x of v)while(x){const j=31-Math.clz32(x);if(!R[j]){R[j]=x;break;}x^=R[j];}return R.filter(Boolean).length;}
const forbidden=[1,2,4,8,16,31],prof=Array(7).fill(0);
for(let m=0;m<64;m++){
 const S=forbidden.filter((_,i)=>m>>i&1);prof[rank(S)]+=S.length%2?-1:1;
}
function gaussian(d,e){
 let a=1n,b=1n;for(let i=0;i<e;i++){a*=2n**BigInt(d)-2n**BigInt(i);b*=2n**BigInt(e)-2n**BigInt(i);}
 if(a%b)throw Error("gaussian");return a/b;
}
const maps=[],onto=[],kernels=[];
for(let d=0;d<=6;d++){
 const q=2n**BigInt(d),a=prof.reduce((s,c,k)=>s+BigInt(c)*q**BigInt(6-k),0n);
 if(a!==(q-1n)**6n+q-1n)throw Error("Petersen polynomial");
 maps.push(a);
 const z=a-onto.reduce((s,c,e)=>s+gaussian(d,e)*c,0n);onto.push(z);
 let GL=1n;for(let i=0;i<d;i++)GL*=q-2n**BigInt(i);
 if(z%GL)throw Error("kernel multiplicity");kernels.push(z/GL);
}
// Independent enumeration of all 6-column matrices for d<=3.
let checked=0;
for(let d=1;d<=3;d++){
 const q=1<<d,L=Array(d+1).fill(0);
 for(let m=0;m<1<<(6*d);m++){
  const C=Array.from({length:6},(_,i)=>m>>>(i*d)&(q-1)),y=C.slice(0,5).reduce((a,b)=>a^b,0);
  if(!y||C.slice(0,5).some(x=>!x))continue;
  L[rank(C,d)]++;checked++;
 }
 if(L.reduce((a,b)=>a+b,0)!==Number(maps[d])||L[d]!==Number(onto[d]))throw Error("matrix census");
}
console.log({kernels:kernels.map(String),checked});
~~~

~~~javascript
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const E=[],id=new Map();for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j])){id.set(i+","+j,E.length);E.push([i,j]);}
const len=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const ok=new Set([0]),bad=[];
for(let z=1;z<1<<15;z++){
 let degrees=Array(10).fill(0),nb=Array(10).fill(0);
 E.forEach(([a,b],i)=>{if(z>>i&1){degrees[a]++;degrees[b]++;nb[a]|=1<<b;nb[b]|=1<<a;}});
 if(degrees.some(x=>x&1))continue;
 const a=degrees.findIndex(x=>x>0),N=[a],S=new Set(N);
 for(let i=0;i<N.length;i++)for(let w=nb[N[i]];w;w&=w-1){const j=31-Math.clz32(w&-w);if(!S.has(j)){S.add(j);N.push(j);}}
 if(S.size===degrees.filter(Boolean).length)ok.add(z);else bad.push(z);
}
const masks=[0,1,2,3,4],perms=[];
function generate(i){if(i===5){perms.push(masks.slice());return;}for(let j=i;j<5;j++){[masks[i],masks[j]]=[masks[j],masks[i]];generate(i+1);[masks[i],masks[j]]=[masks[j],masks[i]];}}
generate(0);
const transforms=perms.map(p=>{
 const v=V.map(x=>V.indexOf(p.reduce((s,j,i)=>s+((x>>i&1)<<j),0)));
 const edge=E.map(([i,j])=>1<<id.get([v[i],v[j]].sort((a,b)=>a-b).join(",")));
 return z=>{let v=0;for(;z;z&=z-1)v|=edge[31-Math.clz32(z&-z)];return v;};
});
const k=x=>x.slice().sort((a,b)=>a-b).join(",");
let spaces=new Map([["0",[0]]]),stats=[];
for(let r=0;r<=5;r++){
 const orbits=new Map();
 for(const [s,H] of spaces){
  if(orbits.has(s))continue;
  const O=new Set(transforms.map(f=>k(H.map(f))));
  O.forEach(s=>orbits.set(s,O.size));
 }
 if(orbits.size!==spaces.size)throw Error("orbit closure");
 const groups={};for(const n of orbits.values())groups[n]=(groups[n]??0)+1;
 const f=Object.fromEntries(Object.entries(groups).map(([sz,n])=>[sz,n/Number(sz)]));
 stats.push([r,spaces.size,Object.values(f).reduce((a,b)=>a+b,0),f]);
 if(r===5)break;
 const nxt=new Map();
 for(const H of spaces.values())for(const u of ok)if(!H.includes(u)){
  const Q=H.map(x=>x^u);if(Q.every(x=>ok.has(x))){
   const Z=H.concat(Q);nxt.set(k(Z),Z);
  }
 }
 spaces=nxt;
}
if(ok.size!==58||bad.length!==6||bad.reduce((a,b)=>a^b,0))throw Error("bad circuit");
for(let s=1;s<63;s++)if(bad.reduce((a,x,i)=>s>>i&1?a^x:a,0)===0)throw Error("extra forbidden relation");
console.log(stats);
~~~
