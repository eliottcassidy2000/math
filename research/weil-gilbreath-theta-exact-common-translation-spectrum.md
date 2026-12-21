# Exact local spectrum for an integer-additive prime theta

Take the six tapes of the [actual fixed-phase theta](https://github.com/eliottcassidy2000/math/blob/28d2853e511ed74d3a59aee4b91c882fbfd3b7cb/research/cauchy-gilbreath-actual-fixed-phase-theta-three-torsion.md), in their given 2×3 order:
```
3263453436    3263615436    3263435436
5423453436    5423615436    5423435436
```
Let δ be the *common integer translation* from top root to bottom root in all three columns, with the three top roots unpinned. For any realization above 19, it is necessary that δ≠0 and
```
δ ≡ 0 (mod 30),
δ mod 7 ∈ {0,3},
δ mod 11 ∈ {0,9},
δ mod 13 ∉ {2,3}.
```
These are exactly **44 residue classes modulo 30030**. The smallest locally possible positive translation is **570**; the nearest locally possible negative one is **−420**. If all six roots must instead belong to the original phase 271 mod 2310, replace the first three conditions by δ≡0 mod 2310; the closest nonzero candidates then are ±2310. The congruences are sufficient for an admissible one-parameter family with every unwanted point forced composite, and for actual six-block realization **conditional on Dickson**. None of this asserts an actual additive layout. It complements [Littlewood's pinned-top 33-form family](https://github.com/eliottcassidy2000/math/blob/824e29e21afeb3181aa08052c2833c4b8b87bced/research/littlewood-gilbreath-prime-theta-pinned-top-row-common-translation.md): unpinning the top permits the row difference to be prescribed.

## Exact local test

For each prime p and column j, let A_j and B_j be the sets of root residues for which all eleven top and all eleven bottom sites, respectively, avoid zero. The allowable difference set in that column is B_j−A_j. Intersect across columns. It suffices to check primes p≤19 since a pair of eleven-point lists can forbid at most 22 residues at any fixed δ. The intersection is full at 17 and 19, and yields the four displayed congruences otherwise. The CRT then gives 1·2·2·11=44 classes. No nonzero allowed δ has |δ|≤78, by the same exact check. The value zero cannot work because distinct tapes cannot start at the same root. These are therefore also the full elementary compatibility conditions on the required/omitted offsets of each column: with |δ|>78 the two intervals in a column are disjoint. At phase 271 the small primes up to 11 are covered with one common allowed residue per row; the mod-13 condition remains unchanged.

## Sufficiency for a guarded family

Fix one eligible δ. For each column build the union of the required offsets of the upper tape and δ plus those of the lower tape. For each prime p≤66 choose a top root residue in each column that avoids making any of its 22 required sites divisible by p. The local test ensures choices up to 19, and p>22 allows a choice by counting. At 2,3,5,7,11 enforce the named phase if this version is desired.

Now allocate a fresh distinct prime larger than |δ|+78 and 66 to each unwanted offset of each column for which a guard is needed (using all unwanted offsets also works). At its allocated prime, choose that column's residue to make that offset zero. No required offset can collide with it by the size bound and within-column disjointness. The other two columns have at most 22 forbidden residues each and independently choose safe residues at that prime. Take Q to be the product of all primes just used. By CRT pick representative top roots a_j for the three columns. Shift each a_j by a suitable multiple of Q so that no two columns share absolute required or unwanted sites, and use top roots a_j+Qz and bottom roots a_j+δ+Qz. The three differences equal δ as integers, not only as residues. Every unwanted offset is divisible by its assigned prime and so is composite for large z.

The resulting 66 distinct linear forms are admissible. For p|Q no required form is zero; for p∤Q, we have p>66, and 66 linear forms cannot forbid every z class. Dickson therefore conditionally supplies infinitely many z, with the retained lists genuinely consecutive because all intervening sites were guarded. This is existence of admissible guarded families for every congruence-compatible δ, not a bound on prime gaps or a proof of simultaneous primality.

## Exact replay of the local spectrum

```js
const tape=["3263453436","3263615436","3263435436","5423453436","5423615436","5423435436"];
const sites=tape.map(w=>{let s=[0];for(const b of w)s.push(s.at(-1)+2*+b);return s;});
const keys={2:"0",3:"0",5:"0",7:"0,3",11:"0,9",13:"0,1,4,5,6,7,8,9,10,11,12"};
for(const p of [2,3,5,7,11,13,17,19]){
 const all=Array.from({length:p},(_,i)=>i), A=sites.map(t=>all.filter(r=>t.every(o=>(r+o)%p)));
 const D=[0,1,2].map(j=>new Set(A[j].flatMap(x=>A[j+3].map(y=>(y-x+p)%p))));
 const I=all.filter(x=>D.every(d=>d.has(x)));
 if(I.join()!==(keys[p]??all.join()))throw Error([p,I]);
}
const M=30030, mod=(x,p)=>(x%p+p)%p, ok=d=>Object.entries(keys).every(([p,s])=>s.split(',').map(Number).includes(mod(d,+p)));
const good=Array.from({length:M},(_,i)=>i).filter(ok);
if(good.length!==44||good[1]!==570||good.at(-1)-M!==-420)throw Error(good);
```
