# The near-minimum prime reset spans have an exact Artin wheel test

Start with [Hardy's forced valuations and first two spans](https://github.com/eliottcassidy2000/math/commit/8b0bd7d0ea967b200395139f3d09ce92c7884b652), [Fermat's actual midpoint packet](https://github.com/eliottcassidy2000/math/commit/783d3bf55d4f2e32a23e9fee1967b82b3d0c6542), and [Ramanujan's append-staircase primitive-root veto](https://github.com/eliottcassidy2000/math/commit/a81385fe24833f9b8a073fc3d09ce92c7884b452). We can characterize the admissible **span increments** eventually, not just price a few individual extensions.

Write Q=2^k. A fastest packet is a length-k top half-gap row whose left column supplies the exact driver Q/2,Q/4,…,1. Write its half-span as Q−1+e, so its raw span is 2Q−2+2e. Each half-gap in Hardy's exact valuation class is its canonical power of two times an odd positive integer; hence e is nonnegative even. Call a pattern wheel-admissible if its top prime offsets omit a residue modulo every prime. This is a necessary congruence condition, not a prime-tuple realization theorem.

## A full near-minimum span classification

Fix an even E≥2 and let L=floor(log₂ E). For every k≥E+L, the wheel-admissible fastest spans with e≤E are **exactly** those whose e−1 is not divisible by an odd prime at which 2 is a primitive root. In particular 0 and 2 are allowed (their e−1 are units).

**Necessity for every packet.** Changing the canonical gap of size 2^j costs at least 2^(j+1) half-span units. Thus all but the last L gaps of a packet with e≤E are forced, regardless of the marked triangle's choices at the end. Translate the raw prime-offset set by −2Q. The forced initial points are
```
−2^(k+1), −2^k, …, −2^(L+1).
```
The last point is 2(e−1). If p divides e−1 and 2 is primitive modulo p, the initial interval of powers already covers all p−1 nonzero residues as soon as k−L+1≥p−1. Here p≤E−1, so the displayed range of k suffices. The endpoint then supplies zero. This is an arithmetic veto on the span, not just on a chosen final shape. The marked Pascal rightmost-input argument in Hardy's proof supplies the valuations before the odd-wheel test; conflating the two would miss this obstruction.

**A witness for every surviving e.** Leave all but the final half-gap canonical, changing the last 1 to 1+e. All cones short of the final column have their original drivers. The right-edge value at each depth folds against the unchanged neighbor of height 2. For an odd input 1+e, each such fold subtracts 2 while the value is at least 3; afterward it is at 1. The row is therefore fastest exactly when k−1≥e/2. The translated offsets are now just k successive negative powers of two, followed by 2(e−1). An odd prime not dividing e−1 misses zero. A prime dividing e−1 can veto only if 2 is primitive there and k≥p−1; conversely it vetoes exactly then. This gives an exact finite-k wheel test for the terminal-only witness and proves eventual sufficiency. The prime 2 always passes since all raw gaps are even.

Thus, for example, every increment e=1+7^a (a≥1) survives for large enough k, because 2 has order 3 modulo 7. Replacing 7 by 23 also works: 2 has order 11 modulo 23. These are arithmetic span families, not a claim that prime packets exist for every cap.

## All shapes versus terminal-only shapes across the linear window

Let k≥16 and let e run over all even values up to 2k−2, the full geometric terminal-only range. Put L=floor(log₂(2k−2)). If the terminal-only pattern fails but another shape of the same span passes, a primitive-root veto prime p dividing e−1 must satisfy k−L+2 < p ≤ k+1. The upper bound is the exact terminal-only test. The lower bound holds because up through k−L+2 the common prefix on *every* shape already covers all nonzero classes, so the terminal zero forces a veto on all shapes. Such p is bigger than (2k−3)/3; since e−1 is odd, e−1=p is then its only positive multiple in range. Therefore **changing earlier gaps can add at most L−1 admissible spans across the entire window**, even though it can add many shapes at an already admissible span.

Thus the limiting fraction of admissible spans among all even increments in this window is [Shannon's terminal-only Euler product](https://github.com/eliottcassidy2000/math/commit/49faab9c26f78cfa4533dd6753c40cb9775eedf8), over odd primes with primitive root 2. For a finite set of these primes use CRT on the odd integers e−1. If their reciprocal sum diverges, finite products bound the fraction above and tend to zero. Otherwise, the additional excluded relative fraction from primes above Y is at most twice their reciprocal tail, because there are at most (2k−3)/p positive multiples of p in the window. This also accounts for prime-wheel truncation at k+1. The L−1 exceptional spans have vanishing proportion. Neither the value of that product nor the occurrence of actual prime packets is assumed.

## The third span and actual packets

For every k≥5 the **third wheel-admissible span** is 2Q+14 (e=8). At e=4 or 6, the endpoint completes the wheel modulo 3 or 5 respectively, using only the forced prefix with L=2. At e=8, the valuations leave exactly four possible final triples, following the unchanged prefix:
```
(4,2,9), (4,6,5), (4,10,1), (12,2,1).
```
In the last two triples a penultimate translated offset is 12, so modulo 3 they supply the missing zero and are vetoed. The first triple passes by the terminal-only test. For (4,6,5), the translated suffix is (−8,4,14); outside p=7 it misses zero, and at 7 the prefix's negative powers together with this suffix still omit 1 and 2. The shortest geometry of (4,6,5) is already verified at k=3 by direct difference; (4,2,9) first works at k=5. A valid row u extends by prepending the next dyadic gap: if its wall is d₀,d₁,… with d_j=2d_(j+1), the new row after t≥1 cuts is (d_(t−1), Δ^t u), by induction. This proves both witnesses at all later k.

For cap 32, the third span is 78. The (4,6,5) type actually occurs in the consecutive primes
```
3583871, 3583903, 3583919, 3583927, 3583939, 3583949.
```
The half-gaps (16,8,4,6,5) have driver (16,8,4,2,1). The sieve below checks consecutiveness and finds the first such occurrence. A sieve through twelve million also independently confirms the other type from 11,649,731 ([Cauchy and Hadamard's concurrent verification](https://github.com/eliottcassidy2000/math/commit/1f14e05ad1058bea424d060689e4cf0ffd379481); [Ramanujan's concurrent third-span theorem](https://github.com/eliottcassidy2000/math/commit/89a0edcbe365bd7f833ad7fc3ba55d0075d8a9da)). The new claim here is the complete eventual spectrum of increments up to arbitrary fixed excess, not the isolated third-span result alone. Because the only lower intervening wheel vetoes use 3 or 5, and neither 3 nor 5 begins with a raw gap as large as 32, 78 is also the third **actual** span at this cap, following the previously verified spans 62 and 66. No actual existence at arbitrary cap, infinitely frequent reset, or left-wall transfer is asserted.

## Finite cutoff for any fixed suffix

The forced prefix also gives a finite wheel search even when determining which *shapes* share a span. After translating by −2Q, the L suffix points have size at most 2E in absolute value. Each is nonzero: its last added raw gap has a strictly lower 2-adic valuation than every earlier term. Thus every p>2E misses zero. In addition, if 2 is not primitive modulo p, the prefix can cover at most (p−1)/2 classes; the L suffix points cannot fill the rest unless p≤2L−1, as in [Gauss's independent fixed-tail wheel test](https://github.com/eliottcassidy2000/math/commit/870dcf363b983fb5df68b0da3d53bf1c07d72a16). At p≤2E the prefix eventually becomes the negative cyclic subgroup generated by 2, and the translated suffix does not change with k. For any fixed E, this stabilizes the list of individual arithmetic vetoes, not only the attainable span list. At E=16 exactly four suffixes are eventually admissible: the two smallest and the two just listed. The count below checks all 36 possible suffixes from the valuations, not only a list of tested prime examples.

```js
function patterns(E){
 const L=Math.floor(Math.log2(E)), out=[];
 function go(j,e,row){
  if(j<0){out.push({e,row});return;}
  const a=2**j;
  for(let q=0;e+2*a*q<=E;q++)go(j-1,e+2*a*q,row.concat(a*(2*q+1)));
 }
 go(L-1,0,[]);return {L,out};
}
function stableVeto(L,E,row){
 let v=-(2**(L+1));
 const tail=[];for(let b of row){v+=2*b;tail.push(v);}
 for(let p=3;p<=2*E;p+=2){
  let j=2;while(j*j<=p&&p%j)j++;if(j*j<=p)continue;
  const r=new Set(tail.map(u=>(u%p+p)%p));for(let u=1;!r.has(-u);u=2*u%p){r.add(-u);r.add((p-u)%p);}
  let covered=true; for(let j=0;j<p;j++)if(!r.has(j)){covered=false;break;}
  if(covered)return p;
 }
 return 0;
}

const {L,out}=patterns(16);
const survivors=out.filter(o=>!stableVeto(L,16,o.row));
if(out.length!==36||survivors.map(o=>o.e).join()!=='0,2,8,8')throw Error(JSON.stringify(survivors));
function firstWitnesses(N,rows){
 const bad=new Uint8Array(N+1);
 for(let a=2;a*a<=N;a++)if(!bad[a])for(let b=a*a;b<=N;b+=a)bad[b]=1;
 const P=[];for(let a=3;a<=N;a++)if(!bad[a])P.push(a);
 return rows.map(row=>{for(let i=0;i+row.length<P.length;i++)if(row.every((d,j)=>P[i+j+1]-P[i+j]===2*d))return P.slice(i,i+row.length+1);return null;});
}
console.log(firstWitnesses(12000000,[[4,6,3],[8,4,6,3],[8,4,6,5],[16,8,4,2,9],[16,8,4,6,5],[32,16,8,4,2,9],[32,16,8,4,6,5]]));

```
