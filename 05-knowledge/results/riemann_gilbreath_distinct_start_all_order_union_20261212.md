# An exact overlap formula for all 80 depth-99 Gilbreath witnesses

The [first-overlap result](https://github.com/eliottcassidy2000/math/commit/2640e7d42f8505bd1032bf823a91a2e56c54ab08) corrects word-start counts for one added prime. The entire distinct-start count has an exact **270-term formula per orientation**, with terms supported on 101 through 106 marked sites. The union of all 40 words in one orientation is itself admissible. Hence 40 is the sharp potential multiplicity at a start, and Dickson's prime-tuples conjecture would realize every multiplicity in the exact list below. This does not assert any observed prime realization.

## The Boolean factorization and its term counts

Use the [95 common sites plus four independent menus](https://github.com/eliottcassidy2000/math/commit/a559aec53821c4dedab7a4187fee8fb4f232648b). For each offset x, write P_x for the indicator that n+x is prime, and set P_U=∏_(x∈U) P_x. The event that at least one word is present is exactly the common-site event times the AND of the four events “at least one option in this menu is present.” Expand each menu OR by inclusion-exclusion, using P_U P_V=P_(U∪V). This reduces the exponential inclusion-exclusion over words to three two-choice expansions and one five-choice expansion. All four menu site sets are disjoint.

For any two-choice menu the absolute coefficient histogram by extra sites is 2+u, with signed histogram 2−u. For the five-choice menu there are five triples with coefficient +1, four different four-site unions (three coefficient −1 and one coefficient −2), and the full five-site set with coefficient +1. The four-site term of absolute coefficient two is {102,106,114,120}. Thus the generating polynomial for the number of distinct terms by added sites is (2+u)^3(5+4u+u²), and the signed coefficient sum is (2−u)^3(5−5u+u²).

| Added sites | Distinct terms | Signed coefficient sum |
|---:|---:|---:|
| 0 | 40 | 40 |
| 1 | 92 | −100 |
| 2 | 86 | 98 |
| 3 | 41 | −47 |
| 4 | 10 | 11 |
| 5 | 1 | −1 |

All terms of one layer have the same sign. At the first layer the 92 terms are 84 doubles and eight triples in this orientation, exactly half the first-overlap census. Reflection preserves the terms and their coefficients, but the two orientations require different starts mod 7: the displayed orientation starts at 1 mod 7 and the reflected one at 5 mod 7. Indeed reflection changes the missing offset 6 mod 7 to 2 mod 7. Thus for n>7 their occurrence events are disjoint and the two expansions are added, not multiplied. This is a pointwise identity for actual prime indicators.

The 106-site maximal union passes all local admissibility checks. In the displayed orientation it leaves exactly one start class at each prime through 47, giving
```
 n ≡ 480615398314746577 mod 614889782588491410 (= 47#).
```
All subpatterns in the expansion are therefore also admissible. The replay checks all primes through the span 946; larger primes cannot veto 106 sites.

## What the expansion counts, and what its truncations imply

At any start with a word present, the word multiplicity is the product of the numbers of feasible options in each menu. In the five-choice menu the possible positive counts are 1,2,3,5 (not 4); the other menus have one or two. The resulting exact list is
```
1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 40.
```
No higher multiplicity is possible. Conversely each listed product comes from a choice of prime/composite indicators on the 11 variable sites. Under Dickson, prescribe the prime sites and use one distinct auxiliary prime greater than 946 per site prescribed composite. The prescribed primes remain admissible on that progression: at each auxiliary prime none of their offsets collides with its forced composite offset; at every other prime the modulus is invertible. This gives the conditional realization, with no assertion about intervening sites outside the menu. In particular the 40-fold case is exactly the full 106-site prime tuple.

For a precise conditional asymptotic beyond first overlap, let M(X) be the distinct-start count and M_r(X) the signed expansion cut off after r added sites, *using actual tuple counts* in the retained layers. For 0≤r<5, each omitted term in the first omitted layer has sign (−1)^(r+1). Under the ordinary finite-family Hardy–Littlewood asymptotics,
```
M_r(X) − M(X)  ~  (−1)^r · L_(r+1) X/(log X)^(102+r),
```
where L_j is the sum of absolute coefficient times singular series over both orientations in layer j. It is positive by admissibility. M_5=M identically. No higher-order error term for the retained smaller prime tuples is needed, because those terms were never replaced by their asymptotic equivalents.

## Archive connections

- [Boolean CRT palettes and cube outmaps](https://github.com/eliottcassidy2000/math/commit/743fea6c5e68e88f97ae7e6cb6ad35114d4a999f) separate face tests from exact Cartesian-product identities; here the literal product of menu choices proves the pointwise event factorization.
- [The constructive shared-prime wheel cutoff](https://github.com/eliottcassidy2000/math/commit/1a84d5889e185cebc1aafa47f524d107009b00ba) separates CRT compositeness forcing from the unsolved prime-existence step. The same distinction is essential for realizing the multiplicities.
- [Adaptive subset seam probes](https://github.com/eliottcassidy2000/math/commit/6c351ee6b82991cfe920398d3b6af277bb7784dd) exploit a factor structure rather than a flat list of subsets. Here 270 weighted unions replace inclusion-exclusion over all 40 words.

## Replay

Copy the declaration of `words` from the [80-word verifier](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4) and append:
```js
const offsets=w=>{const a=[0];for(const x of w)a.push(a.at(-1)+2*Number(x));return a;};
const menus=[[[12],[16]],[[106,114,124],[102,114,124],[102,106,120],[106,114,120],[102,114,120]],[[252],[256]],[[532],[540]]];
const Hs=words.map(offsets).filter(s=>!s.some(x=>x%7===6));
const core=Hs[0].filter(x=>Hs.every(s=>s.includes(x)));
const pts=[];for(let a=0;a<2;a++)for(let b=0;b<5;b++)for(let c=0;c<2;c++)for(let d=0;d<2;d++)pts.push([a,b,c,d]);
const ps=[];for(let p=2;p<=946;p++)if(ps.every(q=>p%q))ps.push(p);
function unionMenu(L){
 const M=new Map();
 for(let mask=1;mask<2**L.length;mask++){
   const u=new Set();let pop=0;for(let j=0;j<L.length;j++)if(mask>>j&1){pop++;for(const x of L[j])u.add(x);}
   const P=[...u].sort((a,b)=>a-b),key=P.join(",");
   if(!M.has(key))M.set(key,[P,0]);M.get(key)[1]+=(-1)**(pop+1);
 }
 return [...M.values()].filter(x=>x[1]);
}
const bank=[{sets:[],coef:1}];
for(const L of menus){
 const B=bank.splice(0);for(const {sets,coef} of B)for(const [u,e] of unionMenu(L))bank.push({sets:sets.concat(u),coef:coef*e});
}
for(const g of bank){
 g.s=[...core,...g.sets].sort((a,b)=>a-b);g.r=g.s.length-101;
 g.h=ps.map(p=>p-new Set(g.s.map(x=>x%p)).size);g.adm=g.h.every(x=>x>0);
}

const tally=Array.from({length:6},()=>[0,0]);const keys=new Set();
for(const u of bank){
 if(u.adm===false||Math.sign(u.coef)!==(-1)**u.r)throw Error("admissibility/sign");
 keys.add(u.s.join(","));tally[u.r][0]++;tally[u.r][1]+=Math.abs(u.coef);
}
if(keys.size!==270||JSON.stringify(tally)!=="[[40,40],[92,100],[86,98],[41,47],[10,11],[1,1]]")
 throw Error("census");
const full=bank.find(x=>x.r===5);
let a=0n,M=1n;
for(const p of ps.filter(p=>p<=47)){
 const ok=Array.from({length:p},(_,b)=>b).filter(b=>full.s.every(x=>(x+b)%p!==0));
 if(ok.length!==1)throw Error("start class");
 let z=0n;while((a+M*z)%BigInt(p)!==BigInt(ok[0]))z++;
 a+=M*z;M*=BigInt(p);
}
if(a!==480615398314746577n||M!==614889782588491410n)throw Error("CRT");
const V=[...new Set(menus[1].flat())],possible=new Set();
for(let mask=0;mask<32;mask++){
 const r=menus[1].filter(row=>row.every(x=>mask>>V.indexOf(x)&1)).length;
 for(const j of [1,2,4,8])possible.add(j*r);
}
if([...possible].sort((a,b)=>a-b).join()!=="0,1,2,3,4,5,6,8,10,12,16,20,24,40")
 throw Error("multiplicity");
```
