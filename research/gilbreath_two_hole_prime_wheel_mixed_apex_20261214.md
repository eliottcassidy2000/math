# Only two-hole primes couple the two boundary seeds

The [actual prime rectangles](https://github.com/eliottcassidy2000/abstract-structures/blob/840930f34acbc3409603fb1ce906eb48e7a30f20/abstract-concepts/gilbreath-mixed-carry-matching-rank-and-actual-four-by-four-prime-grid.md) have two distinct issues: whether a proposed pair of boundary seeds can come from prime labels, and what the exact fold returns on that pair. We can join the prime-wheel filter with the [marked Laurent circuit](https://github.com/eliottcassidy2000/math/blob/ac4b7906b3025eaf48b2f4c6bf93554b4260b249/research/gilbreath_laurent_provenance_shared_fold_20261214.md) before reading the apex. The wheel can delete a height that neither one-end test deletes.

## Exact prime-local test

Anchor the *second* prime label as the origin. Let S be the set of all fixed labels strictly between the two ends relative to this anchor, with first coordinate 0 and last coordinate C. With left and right half-gaps x and z the two movable labels are -2x and C+2z. For an odd prime p, put R=F_p minus (S mod p). This is the set of allowable starting-translate classes after negating residues, before inserting the endpoints. The entire packet is admissible at p exactly when

    R minus {-2x, C+2z} is nonempty.

If |R|≥3 every pair passes. If |R|=0 none passes. If |R|=1, both end labels must individually avoid its single residue, a separable filter. Only |R|=2 gives true coupling: it prohibits the two orders in which the ends can occupy both missing residues. An endpoint occupying just one hole is not grounds to drop it. The prime 2 is automatic for even offsets and an odd translate. Only primes up to the number of labels need a nontrivial check. A prescribed base congruence can be imposed separately: at a prime where it fixes the base, the forbidden end labels at that base are individual masks.

Over a prime with two holes, the acceptance matrix on all endpoint residue classes has exact rank three over every field. In fact it is the all-ones matrix minus two single rectangles, one for each order of occupying the two holes. Restrict to the two hole classes and one safe class on each axis; that 3-by-3 minor has determinant ±1. For k two-hole primes the CRT acceptance matrix is their tensor product, with exact rank 3^k on full residue grids; one-hole primes contribute rank one. Thus only the genuinely mixed wheel factors consume separable terms. Restricting to actual allowed seed banks can lower the rank. This concerns wheel admissibility, not prime frequencies or independence.

For implementation, a one-hole mask is a projection of each seed's Laurent degree separately. Expand each of the k mixed masks as 1 minus its two forbidden rectangles; apply the corresponding paired Laurent-degree projections, count the mixed target height with the transport circuit, and add the resulting signed counts. This is an exact finite joint filter on physical seed pairs, not a local-to-global claim about observed primes. With a fixed finite admissible pattern, forcing the gaps to be consecutive by CRT and Dickson is conditional as in the linked grid proof.

## Three actual corners, one impossible

Take the two exact middle half-gaps (1,3). Then S={0,2,8}, C=8. At p=5 the holes are {1,4}. Left half-gaps are 9 and 27; right half-gaps are 6 and 18. The sign chambers before the last fold are the same since x>3 and z>5. In this chart the final height is |x-z+2|:

    (x,z)       prime list                                     height
    (9,6)       54521  54539  54541  54547  54559                 5
    (9,18)     392741 392759 392761 392767 392803                 7
    (27,6)     551597 551651 551653 551659 551671                23
    (27,18)         impossible at p=5 above the small primes     11

All three lists agree positionwise modulo 12 and are consecutive by trial division. In the missing cell -2x occupies hole 1 and C+2z occupies hole 4. That packet exhausts the prime-5 residues and cannot be translated into five primes all greater than 5. The deletion is a wheel obstruction, not a missing witness in the search. Separate left and right masks see both values alive, yet the true grid loses the height 11. There is no claim about the prime-2 boundary.

```js
const W={"P":[[54521,54539,54541,54547,54559],[392741,392759,392761,392767,392803],[551597,551651,551653,551659,551671],null],"pairs":[[9,6],[9,18],[27,6],[27,18]],"ap":[5,7,23,11],"bad":3,"max":551671};
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function apex(t){while(t.length>1)t=t.slice(1).map((v,i)=>Math.abs(v-t[i]));return t[0]}
for(const [i,[x,z]] of W.pairs.entries()){
 const offsets=[0,2*x,2*x+2,2*x+8,2*x+8+2*z];
 const blockers=[2,3,5].filter(p=>new Set(offsets.map(o=>o%p)).size===p);
 if(String(blockers)!==(i===W.bad?'5':''))throw Error('wheel');
 if(apex([x,1,3,z])!==W.ap[i])throw Error('apex');
 const list=W.P[i];if(!list)continue;
 if(list.some((v,j)=>v-list[0]!==offsets[j]||(v-W.P[0][j])%12))throw Error('offset or chart');
 const actual=[];for(let n=list[0];n<=list.at(-1);n++)if(prime(n))actual.push(n);
 if(String(actual)!==String(list))throw Error('consecutive');
}
console.log('Verified all three prime windows and the unique blocked apex');
```
