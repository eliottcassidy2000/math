# An actual two-toggle XOR square at sharp span 140, in one full wheel phase

The first three corners came from [Hadamard's phase-6 same-template pair](https://github.com/eliottcassidy2000/math/blob/a873915894b1e4cc12d2cd51a933752386b9f884/research/hadamard-gilbreath-140-span-same-phase-opposite-apex-one-slot.md) and the [second one-toggle route and global phase-bank proof](https://github.com/eliottcassidy2000/math/blob/a36be08155b3ef7d751620d8b06c5bd5a8781ddf/research/gilbreath-span-140-reflected-prime-witness-and-shared-phase-banks.md). The last corner is now verified by exact trial division at **2,349,176,962,523**.

All four are sharp template 4, and all starts are **83 modulo 2310**, hence 6 modulo 77. They have the same eight fixed positions 0,14,18,48,56,98,138,140; the sixth and eighth sites vary:
```
path mask   start                choice pair    interior integer apex
8              2349176962523        68,108          2
10          6078521148303533        68,128          0
12               27836133023        86,108          0
14          2954626377934853        86,128          2
```
Thus the two toggles form an actual XOR square: the apex is 0 exactly when the bits differ. It is a complete face of the five-toggle cube, not the full cube or a statement at the leading prime 2. The starts are different physical integers in the same wheel residue.

## Exact new certificate

Every position of the 141-position window is checked independently of the search. The search presieved the literal phase-6 CRT wheel with primes through 2000 and then screened primes; this proves no minimal-start claim.

```js
const newCorner=(()=>{const x=2349176962523, expected=[0,14,18,48,56,68,98,108,138,140],p=[];
for(let a=2;a*a<=x+140;a++){let ok=true;for(let b of p){if(b*b>a)break;if(a%b===0){ok=false;break}}if(ok)p.push(a)}
let actual=[],comp=[];for(let o=0;o<=140;o++){let f=p.find(q=>(x+o)%q===0);if(!f)actual.push(o);else if(!(o&1))comp.push([o,f]);}
let h=actual.slice(1).map((o,i)=>(o-actual[i])/2),v=h;
while(v.length>1)v=v.slice(1).map((y,i)=>Math.abs(y-v[i]));
if(String(actual)!==String(expected)||x%77!==6||v[0]!==2)throw Error(JSON.stringify({actual,v}));
return {x,actual,comp,h,pcount:p.length};})();
const starts=[newCorner.x,6078521148303533,27836133023,2954626377934853];
if(starts.some(x=>x%2310!==83))throw Error("wheel mismatch");
for(const A of [68,86])for(const B of [108,128]){
 const o=[0,14,18,48,56,A,98,B,138,140];
 let a=o.slice(1).map((x,i)=>(x-o[i])/2);
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a[0]!==2*((A===68)===(B===108)))throw Error("not XOR");
}
console.log(newCorner);
```

## Exact fault price on this face

Allow the ten raw mod-77 positions and the 45 exact spans between physically marked sites, each read at most once. The two inclusion-minimal opposite-apex disagreement supports are the two variable stars. Each has size 10 (one raw plus nine spans), and their intersection is exactly the span between the two changing slots. All opposite-apex pairs differ in one bit, and all possible one-bit changes occur on the four actual tapes.

For any requested fixed separation h≥1 the minimum is 2h−1 for h≤10 and impossible for h>10. Every optimal bank keeps the shared span and chooses h−1 private reads in each of the two stars, independently: there are binom(9,h−1)^2 optima. This includes the ordinary fixed lie-and-erasure rule h=2t+e+1 for t silent lies and e announced erasures. The unprotected shared span alone returns one of 22,40,42,60, distinguishing all four tapes.

With one silent lie and no erasures the **adaptive** optimum is four, against the fixed cost five. Read the shared span and then one binary read from each private star. If the shared response is invalid, the two private reads are exact. If one private report is invalid, the shared response is exact. If both private values disagree with the valid shared report, the shared report is the lie. In the only unresolved case, one bit disagrees; a fresh read of that bit decides. For the lower bound, if the first query is not the mutual span, a valid answer leaves two opposite-apex clean tapes, which two further queries cannot distinguish under one lie. If the shared span is read first, report the value for 00. Whatever single-bit or constant query comes next, answer truthfully for 00 and for a one-bit neighbor on the unqueried side. The remaining read can be answered truthfully for that neighbor and with the one permitted lie for 00. A third read cannot succeed.

Archive transfers: [the unconditional mixed tournament Pfaffian](https://github.com/eliottcassidy2000/math/commit/261d5654cd2c111cdeeaa58d613b60fec71c0ef8) suggests explicitly retaining the one joint test that sees both slots; [the Pollock Laurent rail](https://github.com/eliottcassidy2000/math/commit/b4a4b19e865ee8281c21f5d15ac4a9e50fa1fe38) suggests testing both disjoint marked branches instead of inferring the fourth from the first three; [the rooted cycle-code distance](https://github.com/eliottcassidy2000/math/commit/862b839e60b1846e3aae058d7b78e77d95feae4d) suggests charging the shared read once while preserving its participation in both distance constraints.

## Adaptive extension within the feasible fault range

For t lies and e erasures with 2t+e+1≤10, the adaptive optimum is
```
3t+1        if e=0;
3t+e+2      if e≥1.
```
Outside that range even the full bank cannot separate a single-toggle opposite-apex pair at the required distance.

With only private binary reads the exact no-erasure price is 3t+2. Upper bound: read the first bit until one value has t+1 reports. If the minority has m reports, it took t+1+m reads and the other bit needs at most 2(t−m)+1. Lower bound: answer zero until the first bit to receive t+1 reports, with q≤t reports of the other. The remaining two parity possibilities have respective lie budgets t and t−q on the other bit (irrelevant reports can be answered truthfully). A binary threshold now needs 2t−q+1 more queries: keep both possibilities until the combined budgets are exhausted. This exhibits answers that remain ambiguous after 3t+1 successful private reads.

If e=0, a shared read can be simulated with two private reads using at most one shared lie per false pair. The private lower bound therefore gives 3t+1. For the upper bound query the shared span first, and include its indicated first bit as the first vote for that bit. After that bit is certified, let m be its minority count including this first vote. If the first bit of the shared report was right, include its second bit as an initial vote for the second-bit test with remaining budget t−m. If the first bit of the shared report was wrong, it is already among the m spent lies, so do not reuse its second bit. This yields at most 3t+1 total. A malformed shared report spends a lie immediately.

For e≥1 query the shared span first. If erased, use the two private threshold tests with e−1 remaining erasures; otherwise run the preceding shared-first strategy, skipping erasures. This gives 3t+e+2. The private stars have enough distinct probes: if the shared span was erased, a private bit needs at most 2t+1+e−1≤9 physical probes; if it is valid, either its vote removes a read or a detected lie lowers the budget. For the lower bound, reserve an erasure for the mutual span whenever queried, spend e−1 on other queries, and use the hard private replies above. If the mutual span has not appeared before the last private read needed to leave the ambiguous state, spend the reserved erasure on that next query instead. Either way this forces e erased attempts and at least 3t+2 answered private queries.
