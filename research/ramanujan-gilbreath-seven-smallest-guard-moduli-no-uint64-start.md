# The first seven full guard moduli fail below 2^64

For the four 13-site templates with 6/12 gaps and at most four 12s, the [minimum guard modulus](https://github.com/eliottcassidy2000/math/blob/b3c10c3439286112f1ad627224f547d2869ead92/research/gilbreath-thirteen-site-minimum-crt-guard-modulus.md) is 43#, and [its full phases have no marked-prime start below 2^64](https://github.com/eliottcassidy2000/math/blob/aad1f4905eb038b2cbcb74768e75a9c592f73fa7/research/gilbreath-thirteen-site-minimum-guard-progressions-no-uint64-start.md). The same exclusion holds for the **six next smallest possible moduli**. Every one of these seven moduli really supports complete guard phases on all four templates. The largest checked modulus is **17,950,765,548,105,390**, from 43→59. This is a guard-modulus bound, not a bound on unrestricted consecutive-prime starts; a different prime set can guard the same template. Nor is finding or excluding a 13-site packet a proof of Gilbreath's prime-2 statement.

| Replace one odd guard | Modulus | Phases per outer / middle template | Template/start pairs below 2^64 | Survived trial sieve |
|---|---:|---:|---:|---:|
| 43→47 | 14,299,762,385,778,870 | 2205 / 5306 | 19,378,444 | 2,554 |
| 41→47 | 14,997,311,770,451,010 | 3128 / 5486 | 21,190,496 | 2,664 |
| 43→53 | 16,125,263,966,942,130 | 2205 / 5867 | 18,468,148 | 2,233 |
| 37→47 | 16,618,642,772,661,930 | 2734 / 5798 | 18,941,103 | 2,275 |
| 41→53 | 16,911,862,209,231,990 | 3128 / 6008 | 19,930,336 | 2,390 |
| 43→59 | 17,950,765,548,105,390 | 2205 / 5867 | 16,590,085 | 2,006 |

All **14,122** remaining template/start pairs on the six new moduli have an explicit base-2 strong compositeness witness at a marked site. This checks **114,498,612** new modulus/template/start triples; the same start can occur under multiple guards, and no cross-modulus deduplication is claimed. Both reflected templates are independently screened for primality.

## Why these are the next moduli

Any complete squarefree guard with trusted parity needs at least thirteen odd primes by the minimum-count theorem. Fourteen odd primes cost at least 47#, which exceeds the last bound. With exactly thirteen, repeatedly advance one of the strictly increasing prime indices, beginning at (0,…,12) among odd primes. Every tuple is reachable, and each move increases the product. A product-ordered queue with duplicate tuples removed thus enumerates the global order, not just the order of single replacements. The first untested tuple uses **two** replacements, 41 and 43 by 47 and 53, at **18,485,058,693,811,710**.

## Enumeration and check

The [minimum-guard scan](https://github.com/eliottcassidy2000/math/blob/aad1f4905eb038b2cbcb74768e75a9c592f73fa7/research/gilbreath-thirteen-site-minimum-guard-progressions-no-uint64-start.md) supplies the offset templates and all CRT and witness routines. Its no-redundant-prime pruning still applies because every complete cover needs thirteen odd primes, even after replacement. The trial sieve now uses every prime from 37 through 2048 that is not already included in the modulus. All observed minimum phases exceed 2048, so it never discards a marked value equal to its trial divisor. The final test needs only compositeness implications, not a deterministic primality theorem.

There is one simple stability result hiding in the counts: for *any* fixed set of twelve other odd guards, replacing the thirteenth by any unselected prime q≥53 leaves the number of fully guarded phases unchanged. Even offsets in [0,96] are distinct mod q; no difference of two such offsets is a nonzero multiple of q. The first twelve tell us which one hole remains, and exactly one residue at q guards it without hitting a mark. A zero-hole prefix is impossible by minimal guard count. Thus the matching 53 and 59 phase counts above are structural. The phases themselves and the calendar of actual starts still differ.

An older exact [seven-mark Dickson guard archive](https://github.com/eliottcassidy2000/math/blob/f3e12908da4fdaaf20ae1f3ffadc7640d4e8babe/research/dickson_consecutive_prime_fold_packets_crt_guard_20261214.md) separates the pinned affine forms from primality. [Odlyzko's actual difference computation](https://doi.org/10.1090/S0025-5718-1993-1182247-7), especially §4, instead bounds the depth at which a true prime block enters the 0/2 region. A 6/12 packet becomes a 0/6 interior after one step of differencing its gaps, so its interior is binary after scaling, but this carries no first-entry guarantee at the prime-2 wall.

## Replay adapter

Keep the source JS from `const run=()=>{` through its matching `};`, dropping the old trailing checks. Change its opening to `const run=P=>{`, remove the old local `const P=[…];`, and use `const PP=primez.filter(x=>x>=37&&!P.includes(x));`. Append:

```js
const base=[3,5,7,11,13,17,19,23,29,31,37,41,43];
const expected=[[43,47,"14299762385778870",[2205,5306],[2844460,2844462,6844755,6844767],[382,372,903,897]],[41,47,"14997311770451010",[3128,5486],[3847445,3847447,6747801,6747803],[457,479,836,892]],[43,53,"16125263966942130",[2205,5867],[2522450,2522446,6711620,6711632],[321,293,804,815]],[37,47,"16618642772661930",[2734,5798],[3034755,3034750,6435799,6435799],[372,362,773,768]],[41,53,"16911862209231990",[3128,6008],[3411908,3411869,6553284,6553275],[398,426,777,789]],[43,59,"17950765548105390",[2205,5867],[2265917,2265947,6029090,6029131],[271,260,730,745]]];
for(const [p,q,M,leaves,tested,surv] of expected){
 const r=run(base.filter(x=>x!==p).concat(q));
 const f=r.flatMap(w=>w.slice(1));
 if(r.some(w=>w[0].mod!==M)||String(r.map(w=>w[0].leaves))!==String(leaves)||
    String(f.map(w=>w.tested))!==String(tested)||String(f.map(w=>w.surv))!==String(surv)||
    f.some(w=>w.full.length||BigInt(w.minResidue)<=2048n))throw Error("prime-set replay");
}
const odd=[];for(let p=3;p<=137;p+=2)if(odd.every(q=>p%q))odd.push(p);
const mod=a=>a.reduce((m,i)=>m*BigInt(odd[i]),2n);
const a0=base.map((_,i)=>i), todo=[a0], seen=new Set([String(a0)]), found=[];
for(let j=0;j<8;j++){
 todo.sort((a,b)=>mod(a)<mod(b)?-1:1);
 const a=todo.shift();found.push(String(mod(a)));
 for(let i=0;i<a.length;i++)if(i===a.length-1||a[i]+1<a[i+1]){
  const b=a.slice();b[i]++;if(!seen.has(String(b))){seen.add(String(b));todo.push(b);}
 }
}
if(String(found)!==String(["13082761331670030","14299762385778870","14997311770451010","16125263966942130","16618642772661930","16911862209231990","17950765548105390","18485058693811710"]))throw Error("product order");
```
