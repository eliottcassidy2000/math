# How many marked vertices does a Paley cubic read need?

The three marks over F₃ in [Cauchy's marked Paley dictionary](https://github.com/eliottcassidy2000/math/blob/be8196659dedc56160fb3efad98f2778f7b3e932/05-knowledge/results/cauchy_64_tilings_27_paley_four_vertex_catalan_dictionary_20261212.md) are an instance of a general result: **for every odd prime power q≡3 mod 4, the ordered source/sink word determines an irreducible monic cubic over F_q.** The word is redundant for large q, and at q=19 and 23 its exact robustness can be measured. This reads a polynomial over a finite field, not an integral generator across primes.

## The ordered word is a code

For an irreducible monic cubic f over F_q, take its three roots in F_(q³). In the Paley tournament on that field, Frobenius cycles these roots and preserves arcs, so they form a directed triangle. Any tag c in F_q is therefore either a source to the triangle or a sink. Its sign is χ_q(−f(c)), since the norm of α−c is −f(c) for a root α. All signs are nonzero. Taking only the difference between source and sink counts, as in [Ramanujan's trace read](https://github.com/eliottcassidy2000/math/blob/501a53fb837ce122e488a76523f75475dc18b08a/05-knowledge/results/ramanujan_catalan_seam64_tiling_symmetry_frobenius4_in27_20261212.md), loses the order of these signs; the recovery statement keeps every tag address.

If f and g are distinct, monic and irreducible, y²=f(x)g(x) is smooth in its projective model, has genus two, and has two rational points at infinity (the product is monic of degree six). The affine fiber at c has two points exactly when the two signs agree; it has none otherwise. Thus for the Hamming distance d between the words,

    #C(F_q) = 2(q−d)+2,
    d ≥ ceil((q+1−4√q)/2)

by Hasse–Weil. The extra +1 in the lower bound is due to the two points at infinity. See the even-degree model in [Galbraith, Lin and Mireles](https://eprint.iacr.org/2008/250.pdf). The bound is positive for q≥19. The only smaller fields with q≡3 mod 4 are q=3,7,11; their exact check below proves injectivity there too.

If D denotes the certified lower bound on minimum distance, any t erased tags and e erroneous signs can be tolerated when 2e+t<D. In particular the ordered tag read experimentally suggested at q=3 is not confined to that field.

## Exact budgets at five small fields

| q | Irreducible monic cubics | Minimum distance | Minimum number of fixed tags for universal recovery |
|---:|---:|---:|---:|
| 3 | 8 | 1 | 3 |
| 7 | 112 | 1 | 7 |
| 11 | 440 | 1 | 11 |
| 19 | 2,280 | 3 | 17 |
| 23 | 4,048 | 3 | 21 |

For q=3,7,11 every single tag occurs as the support of a difference word; alternatively translate any minimum-distance pair. For q=19,23 the supports of distance-three pairs exhaust all triples of tag positions (969 and 1,771). Omitting any three fixed tags is therefore fatal, whereas omitting any two is safe. These are fixed-menu budgets, not adaptive query bounds. For example over F₁₉ one minimum pair is X³+5 versus X³+6, differing exactly at tags 10,13,15.

The result distinguishes two extensions of the original cubic trace: aggregating is a genus-one count; comparing two ordered reads gives a genus-two point count and can recover all coefficients. It does not distinguish integral candidates that are identical modulo the chosen field, and it says nothing about uniqueness in Catalan's theorem.

## Exact replay

Every reducible cubic has a root, so testing nonvanishing on every field element enumerates exactly the irreducibles in these prime fields. The differences are ordinary XOR of tag masks.

```js
function audit(p){
 const mod=x=>(x%p+p)%p, sq=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2))), C=[];
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
  let m=0, ok=true;
  for(let x=0;x<p;x++){const y=mod(((x+a)*x+b)*x+c);if(!y){ok=false;break;}
   if(sq.has(mod(-y)))m|=1<<x;}
  if(ok)C.push({m,f:[a,b,c]});
 }
 const W=Array.from({length:4},()=>new Set);let d=p,best;
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
  const e=C[i].m^C[j].m;let x=e,k=0;while(x){x&=x-1;k++;}
  if(k<d){d=k;best=[C[i].f,C[j].f,e];}
  if(k<4)W[k].add(e);
 }
 return {p,polys:C.length,patterns:new Set(C.map(x=>x.m)).size,d,best,supportCounts:W.map(s=>s.size)};
}
const z=[3,7,11,19,23].map(audit);
const summary=z.map(x=>[x.p,x.polys,x.patterns,x.d,x.supportCounts[x.d]]);
if(JSON.stringify(summary)!=="[[3,8,8,1,3],[7,112,112,1,7],[11,440,440,1,11],[19,2280,2280,3,969],[23,4048,4048,3,1771]]")
 throw Error(JSON.stringify(z));
console.log(z);
```

## Extensions at 27 and 31

[Ramanujan independently obtained the all-field recovery proof and the sharp q=19 budget](https://github.com/eliottcassidy2000/math/blob/2e16c8c8be240a9c4f94259bdabd92b0c6fba4e2/05-knowledge/results/ramanujan_paley_cubic_apex_code_genus_two_distance_20261212.md). The q=23 extension above has the same all-triples obstruction. At q=27 the distance jumps to **six** among 6,552 cubics; exactly 46,332 of the 296,010 six-tag erasure patterns are bad. Thus any five erasures are safe, and some six-tag erasures are safe but not all. At q=31 the distance is **seven** among 9,920 cubics; exactly 62,000 of the 2,629,575 seven-tag patterns are bad. No claim is made here that five or six are the largest specially chosen safe erasures at those two orders.

For q=27 the arithmetic uses θ³=θ+1. This replay counts exact minimum supports, not just pairs attaining minimum.

```js
function higher(p){
 const N=p===27?27:p, mod=(x,q)=>(x%q+q)%q, V=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
 const enc=z=>z.reduce((s,x,i)=>s+mod(x,3)*3**i,0);
 const plus=(a,b)=>p===27?enc(V[a].map((x,i)=>x+V[b][i])):(a+b)%p;
 function mul(a,b){if(p!==27)return a*b%p;const c=Array(5).fill(0);
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=V[a][i]*V[b][j];
  for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]+=c[i];}return enc(c.slice(0,3));}
 const times=Array.from({length:N},(_,a)=>Array.from({length:N},(_,b)=>mul(a,b)));
 const add=Array.from({length:N},(_,a)=>Array.from({length:N},(_,b)=>plus(a,b)));
 const minus=p===27?2:p-1, sq=new Set(times.slice(1).map((r,i)=>r[i+1])), C=[];
 for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(let c=0;c<N;c++){
  let m=0,ok=true;
  for(let x=0;x<N;x++){
   const y=add[times[add[times[add[x][a]][x]][b]][x]][c];if(!y){ok=false;break;}
   if(sq.has(times[minus][y]))m|=1<<x;
  }
  if(ok)C.push(m);
 }
 let d=N,W=new Set;
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
  const e=C[i]^C[j];let x=e,k=0;
  while(x&&k<=d){x&=x-1;k++;}
  if(k<d){d=k;W=new Set;}
  if(k===d)W.add(e);
 }
 let choose=1;for(let j=1;j<=d;j++)choose=choose*(N-j+1)/j;
 return {N,polys:C.length,d,numMinimumSupports:W.size,choose};
}
const zz=[27,31].map(higher);
if(JSON.stringify(zz.map(z=>[z.N,z.polys,z.d,z.numMinimumSupports,z.choose]))!==
 "[[27,6552,6,46332,296010],[31,9920,7,62000,2629575]]") throw Error(JSON.stringify(zz));
console.log(zz);
```
