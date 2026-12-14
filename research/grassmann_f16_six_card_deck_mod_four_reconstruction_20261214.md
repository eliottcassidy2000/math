# Six-card reconstruction on the projective line over F₁₆

The [five-phase exception](https://github.com/eliottcassidy2000/math/blob/52b50d83ba163c3f7c6ac8aa76b6b85b732e7cd4/research/grassmann_five_phase_semilinear_rigidity_and_exact_six_phase_threshold_20261214.md) is fourth-power Frobenius φ. The [twisted Burnside census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) enumerates its two exchanged pairs at each size 6 through 11. Here we ask instead how small *unlabeled subbanks*, counted by their PGL₂ classes, can detect the difference. This is an exact finite replay, not a larger-field theorem. The [group-action reconstruction formulation](https://www.cs.tau.ac.il/~nogaa/PDFS/Publications2/Combinatorial%20reconstruction%20problems.pdf) provides the general deck language; we index by the number of retained points.

## Results

1. At a known bank size at least 6, the vector of multiplicities of the **eight projective six-card types, reduced modulo 4**, reconstructs the PGL₂ class. The smallest working modulus m≥2 is 4: mod 2 collides at size 9 (minimal bitmasks 511 and 1982), mod 3 at size 8 (255 and 1391). Any seven direct coordinates suffice modulo 4, since their total is the known binomial coefficient. No six-coordinate selection suffices. This last bound is for direct deck coordinates, not arbitrary compressed linear combinations.
2. For the specific Frobenius pairs a single signed statistic suffices: **C₉₅−C₁₁₁+C₁₁₉−C₁₂₃**, where C_j counts six-cards with minimum orbit mask j. It changes sign, and is nonzero on all 24 exceptional projective classes. Every deck of size at most 5 is blind to φ, since φ fixes each smaller card type.
3. Every moved bank has stabilizer C₂, whose nonidentity projectivity fixes one point of the ambient line. Hence each of the four moved classes at a given size contains 2,040 labeled banks. The size parity tells whether the fixed point is inside the bank; this alone does not distinguish either swapped pair.

The masks use binary polynomial addresses in F₂[X]/(X⁴+X+1), with bit 16 assigned to infinity. Orbit masks are minima as integers. The four counts in order 95,111,119,123 give this small oriented certificate:

| A | canon(φA) | Counts for A | Counts for φA |
|---:|---:|---|---|
| 95 | 111 | 1,0,0,0 | 0,1,0,0 |
| 119 | 123 | 0,0,1,0 | 0,0,0,1 |
| 319 | 375 | 1,2,0,2 | 2,1,2,0 |
| 431 | 463 | 2,0,1,2 | 0,2,2,1 |
| 447 | 509 | 4,3,5,8 | 3,4,8,5 |
| 479 | 503 | 5,8,3,4 | 8,5,4,3 |
| 1407 | 1787 | 15,18,11,12 | 18,15,12,11 |
| 1471 | 1783 | 12,11,15,18 | 11,12,18,15 |
| 1535 | 1791 | 36,37,33,35 | 37,36,35,33 |
| 1919 | 2031 | 33,35,37,36 | 35,33,36,37 |
| 3967 | 4087 | 71,71,81,82 | 71,71,82,81 |
| 6655 | 6911 | 82,81,71,71 | 81,82,71,71 |

The four-term statistic has minimum support among anti-invariant linear statistics of the six-card counts: a size-six singleton deck in each of the two swapped pairs forces a nonzero coefficient on both members of that pair. Fixed types necessarily have coefficient zero over the integers. This is a small analogue of the [archived tournament modular-deck problem](https://github.com/eliottcassidy2000/math/blob/e4f480fa1088714a08994d95f7f9facc52509c3a/research/tournament-deck-moved-module-newton-polygon.md): the exact read grade and coefficient precision are separate budgets. The group action and arithmetic here are different; the tournament prime-power formula is not used.

## Exhaustive certificate

Every ordered source frame a,b,c of distinct points gives a unique projectivity sending it to ∞,0,1, so the list of maps is complete and has size 17·16·15. Complement or new placements do not need a separate assumption: we enumerate all 2^17 labeled subsets via orbits. The test makes one row per orbit at known sizes ≥6, for 69 rows. The key is a size plus residue vector, so equal keys are exactly comparison failures.

```js
const V=Array.from({length:17},(_,i)=>i),U=(1<<17)-1,I=16;
function mul(a,b){let r=0;while(b){if(b&1)r^=a;a<<=1;if(a&16)a^=19;b>>=1;}return r;}
function pow(a,k){let r=1;for(;k;k>>=1,a=mul(a,a))if(k&1)r=mul(r,a);return r;}
const D=(a,b)=>a===b?0:a===I||b===I?1:a^b;
const maps=[];
for(const a of V)for(const b of V)if(a!==b)for(const c of V)if(c!==a&&c!==b)maps.push(V.map(x=>x===a?I:mul(mul(D(x,b),D(c,a)),pow(mul(D(x,a),D(c,b)),14))));
function act(m,t){let r=0;while(m){const b=m&-m;m^=b;r|=1<<t[31-Math.clz32(b)];}return r;}
const f=V.map(x=>x===I?I:pow(x,4));
const canon=new Int32Array(U+1).fill(-1), size=new Map(), pop=new Uint8Array(U+1);
for(let m=0;m<=U;m++){if(m)pop[m]=pop[m>>1]+(m&1);if(canon[m]!==-1)continue;let L=new Set(maps.map(t=>act(m,t)));size.set(m,L.size);for(let k of L)canon[k]=m;}
const cols=[...size.keys()].filter(m=>pop[m]===6);
if(maps.length!==4080 || cols.join()!=="63,95,111,119,123,125,126,363")throw Error("frame");
const rows=[];
let moved=0;
for(const [m,orbit] of size){
 const partner=canon[act(m,f)];
 if(pop[m]<=5 && partner!==m)throw Error("small type");
 if(pop[m]<6)continue;
 const a=cols.map(()=>0);
 for(let s=m;s;s=(s-1)&m)if(pop[s]===6)a[cols.indexOf(canon[s])]++;
 rows.push([m,pop[m],a]);
 if(partner!==m){
   moved++;
   if(!((a[1]-a[2])+(a[3]-a[4]))||orbit!==2040)throw Error("moved mark");
   const H=maps.filter(t=>act(m,t)===m);
   if(H.length!==2||H.filter(t=>V.filter(i=>t[i]===i).length===1).length!==1)throw Error("stabilizer");
 }
}
if(rows.length!==69||moved!==24)throw Error("row census");
const pass=(d,J)=>new Set(rows.map(([m,n,a])=>[n,...J.map(j=>a[j]%d)].join())).size===rows.length;
const J=cols.map((_,i)=>i);
if(pass(2,J)||pass(3,J)||!pass(4,J))throw Error("precision");
for(const i of J){
 if(!pass(4,J.filter(x=>x!==i)))throw Error("seven coordinates");
 for(const j of J)if(i<j&&pass(4,J.filter(x=>x!==i&&x!==j)))throw Error("six coordinates");
}
```
