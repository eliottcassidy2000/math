# The first 42: an exact Collatz-to-square-sum word compiler

Let T_s(n)=n/2 for n even and (3n+s)/2 for n odd, s in {+1,−1}. For any fixed parity word of length ell, let o count the odd steps. Its affine action is (A n+sB)/D, where A=3^o and D=2^ell. Start with (A,B,D)=(1,0,1); at an even bit double D; at an odd bit replace (A,B,D) by (3A,3B+D,2D). Record the unique entry class r mod D of this word. It is unique by induction: the two lifts of a length-j class mod 2^j separated by 2^j give opposite next parity, since the change at the current endpoint is the odd number 3^o.

**Exact square-sum test.** Put Q=A+D. The positive starts with this itinerary whose endpoint sums to a square with the start are exactly
```
k² ≡ (Q r+sB)/D (mod Q),
n=(D k²−sB)/Q > 0.
```
On the right the quotient in the congruence is integral. Indeed r realizes the word and Ar+sB is a multiple of D. Writing n=r+Dt gives k²=(Qr+sB)/D+Qt. Conversely every square in that congruence yields an integer t and has the correct entry mark, not merely the same modular endpoint. The residue is also sB D^(-1) mod Q. A nonresidue at one odd prime factor of Q suffices to exclude that entire word, but an affirmative congruence certifies only a square-sum pair, not descent; exclude n=T_s^ell(n) when interpreting this as a graph edge.

## Exact short-word stencil

* One step, word 0: n=6h², endpoint 3h², on either rail. Word 1 has none, since k² ≡ 3s mod 5 is a nonresidue for either sign.
* Two steps, word 00: n=20h² and endpoint 5h², both rails.
* Word 01: n=(4k²−2s)/7, with k²≡4s mod 7. It therefore exists only on the plus rail, with k≡±2 mod 7. For k=2 gives the trivial pair (2,2), not an edge.
* Word 10: n=(4k²−s)/7, with k²≡2s mod 7. Again only on the plus rail, with k≡±3 mod 7.
* Word 11: k²≡11s mod 13, impossible for both signs.

The mark uses 5, 7 and 13 as **different denominators derived from the same operation**, not three unrelated integer sightings. The small distinct ordered pairs with both endpoints at most 42 are:
```
both rails: length 1 (6,3),(24,12); length 2 (20,5).
plus only: length 2 (5,4),(9,7),(14,11).
```
This is a finite window of an all-word compiler, not an assertion about a square-sum Hamilton path, or that a start eventually descends. Earlier [shifted square-sum seams](https://github.com/eliottcassidy2000/math/commit/cb77b8a0cfed7809221fb964e6ca799d63636121) add a coordinate shift to compare distant parts of an orbit. The test here uses the actual unshifted endpoints and preserves the whole parity word. The [square-sum path dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/53326a55b2e1d2b75025288492f69642414ddc06) gives the right separate invariant: an edge selector is not a Hamilton ordering.

## A second exact 42 bridge: Egyptian fractions and hyperbolic defect

For sorted integers 2≤a≤b≤c with 1/a+1/b+1/c<1, the smallest positive deficit is **1/42**, uniquely at (2,3,7). For a≥3 the nearest case is (3,3,4), deficit 1/12. If a=2 and b=3 take c≥7; if b=4 take c≥5, giving deficit ≥1/20; if b≥5 the deficit is at least 1/10. The b=2 case is impossible. This is the same extremum as the largest normalized deficit completion 1/d in the following precise sense: among four distinct increasing denominators with total reciprocal sum 1, the largest possible last denominator is **42**, uniquely at (2,3,7,42). The triple calculation bounds 1/d from below by 1/42, and equality attains it. For a hyperbolic triangle with those integer angle denominators, Gauss–Bonnet reads area = π times this deficit, hence the same minimizer. The pairwise-coprime moduli 2,3,7 do **not** give three disjoint residue classes of densities 1/2,1/3,1/7: any two classes intersect by CRT. This is an obstruction to transferring the Egyptian identity as a literal independent wheel tiling. The heptagon's 42 Catalan triangulations are a separate occurrence; no bijection follows.

## Small replay

```js
const want={1:["5,4,10","6,3,0","9,7,10","14,11,01","20,5,00","24,12,0"],
 "-1":["6,3,0","20,5,00","24,12,0"]};
for(const s of [1,-1]){
 const got=[];
 for(let n=1;n<=42;n++){let y=n,w="";for(let j=1;j<=2;j++){
   const b=y%2;w+=b;y=b?(3*y+s)/2:y/2;
   if(y!==n&&y<=42&&Number.isInteger(Math.sqrt(n+y)))got.push([n,y,w].join());
 }}
 if(got.join("|")!==want[s].join("|"))throw Error("short stencil");
}
```

A next proof test is to classify which longer primitive parity words have a square-sum residue at every odd prime of Q, and distinguish it from those that admit an actual first-height crossing. Neither the congruence nor the Egyptian identity alone settles a major conjecture.
