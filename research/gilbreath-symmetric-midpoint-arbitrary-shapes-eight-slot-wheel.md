# Replace equally spaced Gilbreath midpoint probes by an optimal shared shape

In either prime-admissible phase of the exact cap-18 terminal packet, with a flat run of at least seven marks, take r symmetric prime pairs per gap. Their distances from midpoint j are (a_j+k)B with one secondary scale B, a gap-dependent translation a_j, and one common r-element set of arbitrary integer offsets K. The optimal width of K is exactly
```
w(8q+s)=210q + [0,6,30,42,72,90,120,150][s−1],  1≤s≤8.
```
The width is max(K)−min(K), **not** the largest distance to the midpoint. For instance K={0,12,30,42} replaces four terms whose smallest feasible common step was 210 and whose width was therefore 630. It works with all marked endpoints prime, every true midpoint composite, and B=o(gap) along a sequence. No assertion is made about unresolved positions in the gaps.

## The local complement is a difference set

Write C_j for marked constants and H_j for midpoint constants so the respective linear forms are x+2jA+C_j and x+(2j+1)A+H_j±(a_j+k)B. At 3,5,7 the flat run forces A=0. At 2 the two midpoint parities absorb the common shift A, so it suffices to use A=0 in the local test. The displayed endpoint and midpoint constants jointly fill each field of size 2,3,5,7. Thus B cannot vanish at such primes in an all-prime bracket. For a choice of x preserving the marked endpoints, divide by B and use y=a_j. Local admission is exactly
```
for every c in H there is a y with both ±(x+c)/B outside y+K.
```
Equivalently, the complement U of the reduction of K must realize every required signed difference 2(x+c)/B in U−U. At 2 and 3 the maximum palette sizes are one. At 5 the two nonzero signed distance classes are both required, so the maximum is two, and every pair works. At 7 every difference is required because H covers the field. A 3-point complement works exactly when its six ordered nonzero differences are all distinct. Its seven translates are the lines of a cyclic Fano plane (there are two oriented translation orbits of good triples). The maximal palettes are their 4-point complements. The replay checks the precise lists in both packet phases, including the smaller cases and the primes above seven. This is a geometric reason a step-210 progression is wasteful: an eight-slot period is available.

CRT gives 2·3·10·14 = 840 maximal palettes modulo 210, each with eight slots. Every locally admissible K is contained in one palette. For the minimum span on a periodic palette, move the first selected point to the left marked endpoint and use the consecutive occupied sites from there: skipping an occupied site cannot help the span. Advancing eight slots adds exactly 210. Thus only the eight cyclic widths need testing, and the replay gives the table above. The two packet phases give exactly the same extremal table.

For attainability, apply the [symmetric-bracket source](https://github.com/eliottcassidy2000/math/blob/3bf7fab7404087f5629ed19ac3152ab0f3cc935d/research/ramanujan_gilbreath_exact_midpoint_symmetric_brackets_210.md) with K in place of its arithmetic progression. At the small primes assemble the gap translations a_j by CRT. At primes above seven take A=B=0 and use a residue avoiding all marked and midpoint constants. The finite larger-prime test below and the cardinality bound apply. Lift a_j so every a_j+k is positive. Marks and probe endpoints have distinct linear directions. The same spare-prime planes force each midpoint composite (and any desired subfamily of probes composite), while finite-complexity prime forms give realization of all required primes in boxes with B arbitrarily small relative to A. This works for each fixed packet and requested number of probes, not uniformly as they grow.

Related: [the cap-18 reconstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/de1347ed7df6bc2edaca1b78a035e008ff91e66a/abstract-concepts/gilbreath-exact-cap-eighteen-four-phase-wheel-tariff.md), [the two-unit single-probe repair](https://github.com/eliottcassidy2000/abstract-structures/blob/8eee01553d0e961b4de7f833ba5da221520dd834/abstract-concepts/gilbreath-true-midpoint-probes-sharp-two-unit-repair.md) and [the auxiliary-prime cost of fixed repaired probes](https://github.com/eliottcassidy2000/abstract-structures/blob/6bc960dce0b4c489b8e31a448308d31fea227f53/abstract-concepts/gilbreath-repaired-midpoints-exact-large-prime-crt-cost.md). Absolute-width, outlier-probe coverage and secondary-scale shape are different costs.

## Exact integer replay (JavaScript)

```js
const rows=[
 [0,0,4,18,34,34,70,70,70,102,130,150,174,190],
 [0,4,4,18,34,34,70,70,70,102,130,150,174,174]
];
const R=n=>Array.from({length:n},(_,i)=>i);
const mod=(x,p)=>(x%p+p)%p;
const target=[0,6,30,42,72,90,120,150];
function maximal(C,p){
 const H=C.slice(1).map((v,i)=>(C[i]+v)/2), F=R(p);
 const a=R(1<<p).map(j=>F.filter(x=>(j>>x)&1));
 const ok=K=>F.some(x=>C.every(c=>mod(x+c,p))&&
    F.slice(1).some(B=>H.every(c=>F.some(y=>K.every(k=>
       mod(x+c+y+k*B,p)&&mod(x+c-y-k*B,p))))));
 const q=a.filter(ok);
 return q.filter(a=>!q.some(b=>a.length<b.length&&a.every(x=>b.includes(x))));
}
for(const C of rows){
 const primes=[2,3,5,7], [a,b,c,d]=primes.map(p=>maximal(C,p));
 if([a.length,b.length,c.length,d.length].join()!=="2,3,10,14")throw Error("palette counts");
 if(!d.every(U=>new Set(R(7).filter(x=>!U.includes(x)).flatMap(x=>
     R(7).filter(y=>!U.includes(y)).map(y=>mod(x-y,7)))).size===7))throw Error("Fano complements");
 const w=R(8).map(()=>Infinity);
 for(const i of a)for(const j of b)for(const k of c)for(const l of d){
   const P=R(210).filter(x=>[i,j,k,l].every((U,h)=>U.includes(x%primes[h])));
   if(P.length!==8)throw Error("wheel");
   for(const u of R(8))for(const q of R(8)){
     const hi=P[(u+q)%8]+210*Math.floor((u+q)/8);
     w[q]=Math.min(w[q],hi-P[u]);
   }
 }
 if(w.join()!==target.join())throw Error("width");
 const H=C.slice(1).map((v,i)=>(C[i]+v)/2);
 for(const p of [11,13,17,19])if(new Set([...C,...H].map(x=>x%p)).size===p)throw Error("upper wheel");
}
```
