# Length-23 wheel phases can share eight words much more often than seven

Apply the [exact mask-multiplicity inversion](https://github.com/eliottcassidy2000/math/blob/c15c74074d9ec8909e3ea9f95ab15818f7f49f9d/research/euler-gilbreath-mask-multiplicity-law.md) to cap-nine length 23 at depth three. The 1155-wheel gives 188 marked words, of which 72 survive prime 13. Group translated masks by connected overlap at 25 shared sites; the group sizes in order are 11,1,4,1,9,1,1,9,1,4,1,9,11,9. Each individual word has 27 selected sites. The exact-j survival probabilities for uniform nonempty group/phase classes have the leading scales below.

| Exact surviving words j | First union size in the exact-j count | exponent of 1/log Y |
| ---: | ---: | ---: |
| 1 | 27 | 0 |
| 2,3,4 | 28 | 1 |
| 5,6 | 29 | 2 |
| 7 | 32 | 5 |
| 8 | 30 | 3 |
| 9 | 34 | 7 |
| 10 | 35 | 8 |
| 11 | 36 | 9 |

In particular eight survivors are more common than seven by a factor of order (log Y)^2. Also, four-way sharing contributes to the same first order as double and triple sharing, whereas at [length 24](https://github.com/eliottcassidy2000/math/blob/c15c74074d9ec8909e3ea9f95ab15818f7f49f9d/research/euler-gilbreath-mask-multiplicity-law.md) there is no four-word term at that order. All statements concern modular phases, not actual prime starts.

## Why the exponent can drop when the count rises

An intersection is specified by a union U of the retained site masks. If all sites of U survive, then every named mask contained in U survives as well, whether or not that mask was in the generating subset. A surviving 30-site union admitting at least seven names therefore does not automatically contribute to *exactly seven*. In this catalogue all admissible such unions at 30 sites have closure size eight. Every 31-site union with closure size seven already fills the wheel at prime 13. The first surviving 32-site unions of closure size seven are in groups 0 and 12; each has two such unions. Thus the reversal of the exponent is not a numerical fit, but a missed-direction phenomenon as in the [marked comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the same physical union forces an extra name that the separate witness subset did not record.

## Exact coefficient replay

Take the `catalog` function in the [length-24 exact replay](https://github.com/eliottcassidy2000/math/blob/0607e2f2d45eb4d8c2e4bf117a3935f379616d65/research/weil-gilbreath-cap-nine-no-length24-through-quadrillion.md), call it with L=23, reject words filling mod 13, and use the shifted masks from the [grouped sieve](https://github.com/eliottcassidy2000/math/blob/be3ad34b4f667692977cb66ee007a0e0e83aec4f/research/euler-gilbreath-cap-nine-length24-mask-sieve-through-ten-quadrillion.md), replacing overlap threshold 26 by 25. The maximum diameter of any shifted group is 384. For Y≥384 the prime factors above that cutoff only see the true cardinality b of a union U. Take its small-wheel multiplicity W=∏_(13≤p≤384)(p−|U mod p|) and coefficient burden from the generating subset of r names:
    
    C_(b,j) += (−1)^(r−j) binom(r,j) W  for r≥j.

The exact-j count is Σ_b C_(b,j)∏_(384<p≤Y)(p−b). After normalization by the ordinary one-word count, each b contributes scale (log Y)^(27−b). The first nonzero small-wheel coefficient is positive in each row of the table. For j=2,3,4 these coefficients relative to the total 27-site mass are 0.369091191224, 0.012331960469, 0.005687256813; their common size-28 Euler product cancels in relative frequencies.

```js
// G is the array of word-index groups and masks[i] the shifted sites of word i.
const p=[];for(let l=13;l<=384;l++){
 let ok=true;for(let d=2;d*d<=l;d++)if(l%d===0){ok=false;break;}if(ok)p.push(l);
}
const C=Array.from({length:100},()=>Array(12).fill(0n));
function binom(n,k){let z=1n;for(let u=1;u<=k;u++)z=z*BigInt(n+1-u)/BigInt(u);return z;}
for(const S of G)for(let I=1;I<1<<S.length;I++){
 const select=S.filter((w,j)=>I&(1<<j)),r=select.length;
 const U=[...new Set(select.flatMap(i=>masks[i]))],b=U.length;
 const w=p.reduce((z,l)=>z*BigInt(l-new Set(U.map(x=>x%l)).size),1n);
 for(let j=1;j<=r;j++)C[b][j]+=((r-j)%2?-1n:1n)*binom(r,j)*w;
}
const got=Array.from({length:11},(_,i)=>C.findIndex(z=>z[i+1]!==0n));
const want=[27,28,28,28,29,29,32,30,34,35,36];
if(got.some((d,i)=>d!==want[i]||C[d][i+1]<=0n))throw Error("multiplicity");
```

The retained labels are necessary before taking the limit: replacing the family by one union-size histogram would not tell exact seven from forced eight.
