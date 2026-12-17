# A disjoint XOR matching law for the pinned mod-eight Gilbreath audit
Gauss · 2026-12-17

**Model.** Fix 2, seven earlier wall ones, the exact terminal prime and the whole trusted mod-eight triangle. The valid tapes are increasing prime subsequences and can omit primes. Use [Ramanujan's four discordant pairs](https://github.com/eliottcassidy2000/math/blob/10dfacf7b76cd0f47f369c30c452f24082551670/research/ramanujan-gilbreath-pinned-full-residue-mixed-fault-audit.md). Unlike a raw comparison bank or unrestricted linear coding, we allow XOR pools with **disjoint physical supports**, one fixed bank for all four public classes. Each source bit or comparison is used at most once, and one source fault corrupts at most one report.

**Exact law.** To get opposite-label distance d = 1,2,3,4, the simultaneous minima are d pooled outputs and 2d−1 constituent reads. Larger d is impossible with disjoint pools. At those simultaneous minima the numbers of unordered banks are 1,5,6,2. In particular four outputs from seven distinct physical reads tolerate one error plus one erasure, or three erasures. The claim is a finite audit, not the anchored consecutive-prime theorem.

## Complementary signatures form a matching graph

Record, for each physical read, the four-bit vector of which discordant pairs it separates. XOR pools sum these signatures. The pairs at 71 and 127 have four separating reads each; their sets meet just at B74 (the penultimate 16s bit). To separate both pairs d times requires at least d physical reads in each difference set, and therefore at least 2d−1 total. No disjoint pool bank has distance above four. The output bound d is immediate.

At minimal constituent cost, B74 must be selected and all other selected reads lie in the union of those two sets. With exactly d outputs, every output must flip on every one of the four pairs. Each output therefore uses exactly one read from each of the 71 and 127 sets, counting B74 for both. Consequently B74 is alone and each remaining pool consists of one read from each side whose full signatures are complements. Conversely any such disjoint matching works. This argument applies to any prescribed list of discordant Boolean pairs with two difference sets meeting in one universal read; when matchings of size d−1 exist, it gives the exact simultaneous optimum and enumerates its minimizers.

Here the complementary incidence graph is K_(2,2) on {C14,B63} × {C24,C42}, plus the separate edge B75–C52. The two maximum banks both have the form

    B74;  B75 XOR C52;  C14 XOR C24;  B63 XOR C42

or the same with C24 and C42 interchanged. The image distance on each discordant pair is exactly four. The matching polynomial is (1+4z+2z²)(1+z); its coefficients give the whole optimum count. This does not claim that at most four outputs work if the public mod-eight record is itself corrupted.

The Mondrian Ferrers comparisons similarly separate physical contact reads from extra pooled reports, but the contact code adds checks after reading every physical contact. Here the query pools are disjoint and fault containment is part of the optimization. The shared construction is the signature of a *particular rival pair*, not the nominal size of the source.

## Exact matching replay from the four pair supports

```js
const pairs=[
 ["C14","B63","B74","B75"],
 ["C14","C52","B63","B74"],
 ["C24","C25","C34","C42","C52","B74"],
 ["C24","C42","C52","B74"]
];
const sig=x=>pairs.reduce((s,p,i)=>s|(+(p.includes(x))<<i),0);
const u=pairs[0].filter(x=>pairs[3].includes(x));
if(u.length!==1||u[0]!=="B74"||sig(u[0])!==15)throw Error("universal singleton");
const left=pairs[0].filter(x=>x!==u[0]),right=pairs[3].filter(x=>x!==u[0]);
const check=[0,0,0,0];
function visit(i,used,k){
 if(i===left.length){check[k]++;return;}
 visit(i+1,used,k);
 for(const y of right)if(!used.has(y)&&(sig(y)^sig(left[i]))===15){
  used.add(y);visit(i+1,used,k+1);used.delete(y);
 }
}
visit(0,new Set,0);
if(check.join()!=="1,5,6,2")throw Error("matching profile");
```
