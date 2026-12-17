# One addressed orientation checksum lifts the dyadic Gilbreath parity bit

Let a=(a_0,…,a_n) start with 2 and contain only odd entries thereafter. Let d_i^t be its nonnegative absolute-difference triangle, starting at t=0, and let `X` be the ordinary signed forward difference (right minus left). Mark the *first-column* comparisons by
```
z_t = [d^t_1 < d^t_0],       t = 0,…,n−1.
```
No consecutive-prime hypothesis is used. At any depth n≥1,
```
d^n_0 ≡ (X^n a)_0 + 2 Σ_{t<n} z_t  (mod 4).
```
In particular for n=2^r and r≥1 the binomial part telescopes at this precision, giving
```
d^n_0 ≡ a_n + 2( XOR_{t<n} z_t )  (mod 4).
```
Thus the far endpoint's residue mod four and **one addressed bit** (the parity of first-column descents up to that height) distinguish apex 1 from apex 3 under that promise. This bit is an aggregate of comparisons, **not** a claim that one arbitrary original tape entry suffices. If all earlier wall values are one, every marked descent after the initial row is exactly a zero immediately beside the wall. With no `{1,3}` promise this determines only the residue of the apex; 1 and 5 may still coincide.

## Proof

Parity evolves by ordinary forward differences: in row zero exactly one entry is even, and in every later row exactly the leftmost entry is odd. Consequently the difference of adjacent entries is odd only at the first-column comparison (including the comparison at t=0). For all integers u,v,
```
|v−u| = (v−u)+2 max(u−v,0).
```
Modulo four the correction vanishes everywhere off the marked column. At the column it equals 2z_t. Iterating the signed difference from each inserted correction sends a unit at site zero to site zero with coefficient (−1)^k, which is irrelevant after multiplication by two. This proves the first formula. For the second, all interior coefficients of (T−1)^(2^r) vanish mod four except the midpoint coefficient, which is 2. Indeed v_2(C(2^r,j))=r−v_2(j), from C(2^r,j)=(2^r/j)C(2^r−1,j−1) and the latter factor odd. Both endpoint coefficients are +1, and a_0 plus twice the odd midpoint is zero mod four.

## The missing bit cannot be read from the residue tape

Here the last prime in each pair is fixed and every input residue modulo four matches entry by entry.
```
input primes (increasing subsequences)     first eight heights 0..7       depth 8
2 3 5 7 11 13 17 23 29                      2 1 1 1 1 1 1 1                  1
2 3 5 7 11 13 17 19 29                      2 1 1 1 1 1 1 1                  3

2 3 5 7 11 13 17 23 31                      2 1 1 1 1 1 1 1                  1
2 3 5 7 11 13 17 19 31                      2 1 1 1 1 1 1 1                  5
```
The 29-pair differs in the direction of **only the final** wall comparison, not in the preceding direction record. The 31-pair has the **same entire** wall-direction record. In the 29-pair the last adjacent height is 0 versus 4; in the 31-pair it is 2 versus 6. All entries are prime, but at least one intervening prime was skipped in each tape. Thus a sieve that checks only primality of marked sites cannot eliminate these examples; actual consecutivity can. This is distinct from an actual later-prime-block alias: the base 2 is pinned here.

The 29-pair has the smallest possible final prime at depth eight with identical endpoints, ordered input residues and unit wall through depth seven. Up to final prime 23 there is at most one increasing length-nine prime subsequence starting at 2 with a given endpoint; the next prime is 29. No earlier dyadic depth can supply such a pair: through depth two a unit-leading prefix forces 2,3, and through depth four the three earlier unit heights force 2,3,5,7 before the final entry. The same argument gives the first endpoint for the stronger direction-ledger collision (height 1 vs 5): the exhaustive endpoint-29 check below rules out earlier such collisions at depth eight.

## Role of the missing mark

This is the prime-2 counterpart to the [archived oriented-wall obstruction](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_gilbreath_two_width_overlaps_and_oriented_wall.md) and the [axis-aware audit card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/axis-aware-lie-audit-on-paired-cut-codes.md). Here the comparator orientation is compressed into an exact dyadic residue, not assumed to be recoverable from off-wall values. In [Odlyzko §2](https://doi.org/10.1090/S0025-5718-1993-1182247-7), off-wall entries are even, so their next fold is linear modulo four irrespective of sign. The new mark isolates precisely where that simplification stops: the odd wall. What would advance the original conjecture is bounding the *actual integer* adjacent height when the two-sided checks agree, not merely proving its parity or even its residue mod four.

## Replay (JS)
```js
const P=[2,3,5,7,11,13,17,19,23,29,31];
function fold(a){const R=[];for(let b=a.slice();b.length;b=b.slice(1).map((v,i)=>Math.abs(v-b[i])))R.push(b);return R;}
function inspect(a){
 const d=fold(a), z=d.slice(0,-1).map(b=>+(b[1]<b[0]));
 return {wall:d.map(b=>b[0]),z:z.join(""),h:d.at(-1)[0],check:(a.at(-1)+2*z.reduce((u,v)=>u^v,0))&3};
}
const A=[
 [2,3,5,7,11,13,17,23,29],[2,3,5,7,11,13,17,19,29],
 [2,3,5,7,11,13,17,23,31],[2,3,5,7,11,13,17,19,31]
];
const C=A.map(inspect);
if(String(C.map(o=>o.h))!=="1,3,1,5"||C[0].z.slice(0,7)!==C[1].z.slice(0,7)||
   C[0].z===C[1].z||C[2].z!==C[3].z||
   C.some(o=>o.wall.slice(1,8).some(x=>x!==1)||(o.h&3)!==o.check))throw Error("case replay");
for(const j of [0,2])if(String(A[j].map(x=>x&3))!==String(A[j+1].map(x=>x&3)))throw Error("not residue-identical");
const seen=new Map();
for(let m=0;m<(1<<10);m++){
 const a=[2,...P.slice(1).filter((_,i)=>m>>i&1)];
 if(a.length!==9||a.at(-1)>29)continue;
 const c=inspect(a);if(c.wall.slice(1,8).some(h=>h!==1))continue;
 const k=[a.at(-1),a.map(x=>x&3).join(""),c.z].join(":");
 if(!seen.has(k))seen.set(k,new Set());
 seen.get(k).add(c.h);
}
if([...seen.values()].some(h=>h.has(1)&&h.has(5)))throw Error("earlier direction-ledger collision");
```
