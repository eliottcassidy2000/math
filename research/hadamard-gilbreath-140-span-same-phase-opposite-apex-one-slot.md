# Actual same-template same-phase opposite-apex pair at sharp span 140

**The first nonzero witness now has a genuine zero-apex companion with the identical mod-77 phase, identical template, and only one physical slot changed.** This extends [the nonzero-apex certificate](https://github.com/eliottcassidy2000/math/blob/884e4ed6df1f2932cb49151c9b37bc49c92949cc/research/hadamard-gilbreath-140-span-actual-nonzero-apex-guard-witness.md).

| Start | Template | Path mask | Mod77 | Selected offset change | Apex |
|---:|---:|---:|---:|---:|---:|
| 2954626377934853|4|14|6|86|2|
| 6078521148303533|4|10|6|68|0|

The two lists of consecutive-prime offsets:
    0, 14, 18, 48, 56, 86, 98, 128, 138, 140
    0, 14, 18, 48, 56, 68, 98, 128, 138, 140
The two half-gap words:
    7,2,15,4,15,6,15,5,1
    7,2,15,4,6,15,15,5,1
They differ only by one adjacent swap, and both have parity apex zero. The first four leading entries in their absolute-difference triangles agree (7,5,8,6), yet the ultimate values differ. This gives literal prime evidence of a difference hidden by the shared phase and the Rule90 apex.

## Physical observer consequence

The raw mod77 reports at all ten named prime positions are
    (6,20,24,54,62,15,27,57,67,69)
    (6,20,24,54,62,74,27,57,67,69).
Thus the whole raw bank has opposite-apex distance exactly one, and even one announced erasure makes it incapable of distinguishing these two actual windows. Among all 45 exact span reports, precisely the nine incident to the sixth slot (zero-based index 5) distinguish the pair. All other spans cancel the different starting origins and see the same differences. Combined raw plus span distance is exactly ten, for this two-state fiber only. Under t arbitrary lies and e announced erasures one must buy at least 2t+e+1 of these ten named separating reports, and that many suffice for this pair. This is not a budget claim for the full mixed-path tape cube.

## Independent exact certificate

The new zero-apex start belongs to the guard progression
    x=4980069023+6469693230t, t=939537.
The small-prime guard search was specifically restricted to mod77 phase 6 and template 4 masks 10,12. The successful guard was candidate 251, after 51954 presieve survivors; six earlier designated-prime hits had extra primes. This is a search result, not a first-start or minimal-guard claim.

Every integer at all 141 positions was independently checked by enumerating primes through 77964871 (4557635 primes) and marking multiples. All odd-offset positions are even composite integers; the even-offset composite positions have proper divisors:
```
[[2,5],[4,3],[6,13],[8,7],[10,3],[12,5],[16,3],[20,19],[22,3],[24,21493],[26,13151],[28,3],[30,82207],[32,5],[34,3],[36,7],[38,11],[40,3],[42,5],[44,70921],[46,3],[50,7],[52,3],[54,53],[58,3],[60,11],[62,5],[64,3],[66,23],[70,3],[72,5],[74,17],[76,3],[78,7],[80,521],[82,3],[84,13],[86,29],[88,3],[90,31],[92,5],[94,3],[96,19],[100,3],[102,5],[104,11],[106,3],[108,17],[110,13],[112,3],[114,419],[116,61],[118,3],[120,7],[122,5],[124,3],[126,11],[130,3],[132,5],[134,7],[136,3]]
```

Reproduce the exact check for both starts (integer arithmetic below 2^53):
```js
let starts=[2954626377934853,6078521148303533],want=[[0,14,18,48,56,86,98,128,138,140],[0,14,18,48,56,68,98,128,138,140]],ap=[2,0];
for(let t=0;t<2;t++){
 let x=starts[t],N=Math.floor(Math.sqrt(x+140)),D=new Uint8Array((N>>1)+1),f=Array(141).fill(0);D[0]=1;
 function mark(p){let r=(p-x%p)%p;for(let j=r;j<=140;j+=p)if(!f[j])f[j]=p;}
 mark(2);for(let p=3;p<=N;p+=2)if(!D[p>>1]){mark(p);if(p*p<=N)for(let j=p*p;j<=N;j+=2*p)D[j>>1]=1;}
 let Z=Array.from({length:141},(_,i)=>i).filter(i=>!f[i]);if(Z.join()!=want[t].join())throw Error("primes");
 let a=Z.slice(1).map((v,i)=>(v-Z[i])/2);while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 if(a[0]!==ap[t]||x%77!==6)throw Error("phase/apex");
}
```

Three archive connections:
- [Zagier reanchoring without losing carry](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/reanchoring_kernel_20261018c.md) distinguishes reanchoring from a genuine new reading. Here changing the prime anchor doesn't automatically recover the swapped slot; nine other raw anchors are identically uninformative.
- [Marked carry Hodge reciprocity](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/marked_carry_hodge_reciprocity_second_moments_20261209.md) suggests retaining the antisymmetric change on the neighboring gap pair, not just the aggregate.
- [Rule30 quotient-gate query budgets](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/fermat_rule30_quotient_gate_adversarial_query_budgets_20261211.md) suggests distinguishing output recovery from complete input recovery; here the exact apex flips without the raw phase or parity apex.

Both are actual consecutive-prime windows but interior; no first-prime-2 wall counterexample or general Gilbreath proof.
