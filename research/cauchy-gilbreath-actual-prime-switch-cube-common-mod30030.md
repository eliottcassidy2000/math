# Eight actual prime-gap masks in one phase modulo 30,030

All eight words in the actual-prime depth-six switch cube occur with start **16,391 modulo 30,030**. This adds the prime 13 to [Littlewood's common mod-2310 cube](https://github.com/eliottcassidy2000/math/blob/44a61d9e94da597e25228fb4c93b162b650d1157/research/littlewood-gilbreath-actual-prime-three-switch-cube-common-mod2310.md) and upgrades [Euclid's individual co-phase clash](https://github.com/eliottcassidy2000/math/blob/f3e47ad536d27e457473f545139ced7663b0f8a0/research/euclid-gilbreath-actual-prime-collisions-mod30030.md) to equality of the joint distributions on any two named gaps.

| Mask | Starting prime | Depth-six apex |
|---:|---:|---:|
| 0 | 616190811611 | 0 |
| 1 | 122723917691 | 6 |
| 2 | 259897384121 | 6 |
| 3 | 32398902911 | 0 |
| 4 | 659996893931 | 6 |
| 5 | 384553806011 | 0 |
| 6 | 18404142131 | 0 |
| 7 | 396586977161 | 6 |

In mask w, bit j means that adjacent gap pair j is (18,12) instead of (12,18), and the terminal gap is 12. The cumulative endpoints are 0, 30, 60, 90, 102, and precisely one midpoint from each of (12,18), (42,48), (72,78). Each named gap depends on at most one switch. Given two named gap positions, either parity bank of four masks produces the same distribution of their values. Their starting residues match modulo the product 2·3·5·7·11·13 and every divisor thereof. Pascal row six selects the first gaps of the three pairs and the fixed tail, so the two parity banks have differing apex throughout. The search used the 221 residue modulo 2310 and all four compatible lifts modulo 30,030; it does not assert optimality over other lifts of other mod-2310 phases, over other palettes, or over search ceilings.

## Exact trial-division replay

```js
const starts = [616190811611, 122723917691, 259897384121, 32398902911, 659996893931, 384553806011, 18404142131, 396586977161];
const max = Math.floor(Math.sqrt(Math.max(...starts)+102));
const sieve = new Uint8Array(max+1);
for(let p=2;p*p<=max;p++) if(!sieve[p])
  for(let q=p*p;q<=max;q+=p) sieve[q]=1;
const P=[]; for(let p=2;p<=max;p++) if(!sieve[p]) P.push(p);
function prime(n) {
  for(const p of P) {
    if(p*p>n) break;
    if(n%p===0) return n===p;
  }
  return n>1;
}
for(let w=0;w<8;w++) {
  const n=starts[w], want=[0];
  for(let j=0;j<3;j++) want.push(30*j+(w>>j&1?18:12),30*(j+1));
  want.push(102);
  const got=Array.from({length:103},(_,i)=>i).filter(i=>prime(n+i));
  if(n%30030!==16391 || got.join()!==want.join()) throw Error(w);
  let a=got.slice(1).map((x,i)=>x-got[i]);
  while(a.length>1) a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
  if(a[0]!==6*((w^(w>>1)^(w>>2))&1)) throw Error("apex "+w);
}
```

The search used a wheel sieve through 23 (12,096 surviving start rails for these four lifts), cheap tests through 127, then probable-prime filters. The independent certificate above uses none of those filters: it checks every integer in each of the eight 102-wide windows exactly. In particular it does not infer consecutiveness from the designated prime forms alone.

## Mechanism pointers

- [Omission basins](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/research/gilbreath-omission-basin-internal-gap-holes.md) distinguish a selected prime subsequence from an actual gap tape; here trial division certifies all omitted sites.
- [Marked CRT interval torsion](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/research/lonely-runner-kleene-blind-clock-and-crt-interval-torsion.md) retains the common residue chart instead of matching separate projected clocks arbitrarily.
- [Catalan's additive unit-gap chart](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/05-knowledge/results/catalan_torus_knot_fixed_field_20261129/README.md) keeps local congruence information distinct from actual integral witnesses. The improvement here is new unconditional witnesses, not merely a larger admissible wheel.

Neither this result nor its shallow linear decoder addresses Gilbreath's leading wall rooted at prime 2.
