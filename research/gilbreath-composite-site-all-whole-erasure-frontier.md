# Complete whole-site erasure frontier of the 100-panel Gilbreath certificate
2026-12-21. Extends [Hadamard's adaptive ten-site theorem](https://github.com/eliottcassidy2000/math/blob/68fec5866ffd3979c6545f6be22ccbae179bfef5/research/hadamard-gilbreath-composite-site-adaptive-erasure-ten.md), [Weil's composite-site model](https://github.com/eliottcassidy2000/abstract-structures/blob/1804cc3d695af49c0130588bf2fe93cdf598a3f3/abstract-concepts/gilbreath-eighteen-composite-sites-one-erasure.md), and [hundred-panel wheel replay](https://github.com/eliottcassidy2000/abstract-structures/blob/cddc82af41df3d90f5a4efa8be0ed2d84247a434/abstract-concepts/gilbreath-wheel-optimum-and-admissible-opposite-apex-tapes.md). The model is the same planted true-transcript certificate against admissible wrong-apex tapes, with all unanchored wheel conditions kept. Wrong replies are NOT allowed in this result; a whole site's composite report may be erased, and a physical site cannot be reread.

## Abstract erasure law
If there are n disjoint ambiguous blocks and every site belongs to at most one block, any strategy needs n successful reports on the truthful path. With s flagged erasures it needs at least n+s attempted sites in the worst case. At that minimal budget, each block must have at least s+1 distinct *one-shot* certifying sites at the permitted modulus ceiling.

Proof of necessity: follow a path of erased queries in the selected block, with other replies truthful. If any of the first s+1 queries in that block were not a one-shot certificate at its chosen modulus, let this query succeed and erase the next remaining erasure allowance on later attempted sites. If the strategy cannot make all those attempts, it cannot be correct under that many erasures: at least one more success in the selected block is required. If it can, total s erasures have now been spent and at least n+1 successful reports are needed, contradiction. Thus all s+1 alternate first successes must each certify their whole block. The sites are distinct. Sufficiency: visit blocks, try an unused one-shot certificate until one succeeds, make at most n+s attempts. Analogously a fixed optimal n(s+1)-site bank requires each block to contain s+1 individually certifying distinct sites.

## Exact 100-panel application for every erasure count
The eight isolated ambiguous panels have at least 25 sites each; all their sites individually admit certificates and at least 25 have modulus <=59, as verified by the same product-cover calculation below. The ninth block consists of two 25-site panels ending at 435817 and 435859, with 21 common sites and 4 sites exclusive to each. Every common site admits a composite certificate for both panels at once; every exclusive site admits a certificate for its panel alone.

The complete optimal budgets are therefore:
```
whole-site erasures s    adaptive worst attempts    fixed sites
0<=s<=20                 9+s                       9(s+1)
21<=s<=24                10+s                      10s-11
s>=25                    impossible                impossible
```
For s>=21, attaining 9+s attempts would require s+1 distinct joint certificates, but the overlap has only21 common sites. For the upper bound try the common sites until one succeeds. If all21 were erased, try the four exclusive sites on each panel until a success on each. At most24 total erased sites guarantee at least one successful site per panel. The other eight blocks use one success each. Hence exactly one extra success beyond the nine-block baseline suffices. For fixed sites, each 25-site panel needs at least s+1 reads inside it; at most21 can be shared. The union needs 2(s+1)-21=2s-19 reads, plus 8(s+1) for isolated blocks, giving the displayed bound. With s>=25 erase all reads within either 25-site panel.

## Exact modulus ceiling at the sharp budget for s=0..20
Single-site modulus minima for the overlapping block in increasing order are:
```
modulus     factors        sites
24769       17*31*47       435679
244001      17*31*463      435733
674591      31*47*463      435731
1109811     3*17*47*463    435763
11468047    17*31*47*463   435583 435593 435649 435653 435661
                           435709 435739 435751 435769 435779 435817
12817229    19*31*47*463   435577 435619 435623 435637 435641
34404141    3*17*31*47*463 435647
```
The exact ceiling at sharp adaptive and sharp fixed budget is consequently:
```
s=0: 24769
s=1: 244001
s=2: 674591
s=3: 1109811
s=4..14: 11468047
s=15..19: 12817229
s=20: 34404141
```
For s=21..24 the **fixed** minimum-site ceiling remains 34404141, since the minimum union count requires all21 common sites and each can be the sole surviving report of either panel. For adaptive at sharp budget, ceiling <=12817229 suffices for s=21..23 by omitting site435647 and retaining 20 common and 4 exclusive each (capacity24 per panel); optimality of these upper ceilings is not claimed. At s=24 the ceiling 34404141 is sharp even without a budget bound, because the adversary can erase all 24 other sites of the second panel. All exclusive sites have individual optimum11468047.

## Factor-set replay
Use the linked hundred-panel generator up to the end of function wheel. Create the rows exactly as in Weil's previous card, deduplicating wrong tapes, giving 30 and 116 distinct tapes on the two overlapping panels. For every physical site, factor all positive candidate shifted positions S_i−O_i+O_j. Any prime not dividing any such integer rejects no candidate; exclude primes equal to actual panel sites because they cannot be wheel vetoes on the planted data. We also ran with all primes above the minimum actual site excluded; the table is identical. All minimum-factor choices above use only primes <=463. Thus the displayed lower bounds even hold in the broader factor pool, and uppers use the safe small factors. Prime powers add no rejected tapes.

For clarity, here is the exact replacement search after the earlier wheel generator; all relevant positions are below 1.5 million, so trial divisors through1500 suffice. Unlike earlier global minimum searches the bound is local to a site, allowing all order statistics.

```js
const tr=primes.filter(p=>p<=1500),rows=[];
for(const [d,p,S] of out){
 const tar=apex(S.slice(1).map((v,i)=>(v-S[i])/2)),comps=new Map();
 wheel(S,1155,false,(t,k)=>{if(k!==tar)comps.set(t.join(),t.slice())});
 const bad=[];
 for(const t of comps.values()){const O=[0];for(const x of t)O.push(O.at(-1)+2*x);
 if([13,17,19,23,29,31,37,41,43].some(q=>new Set(O.map(x=>x%q)).size===q))continue;
 bad.push(O);}
 if(bad.length)rows.push({p,S,bad});
}
function solveBlock(rs,site){
 const excluded=new Set(rs.flatMap(r=>r.S));let mask=0n,m=new Map(),j=0;
 function factors(n){let a=[];for(const q of tr){if(q*q>n)break;
 if(n%q===0){if(!excluded.has(q))a.push(q);while(n%q===0)n/=q;}}
 if(n>1&&!excluded.has(n))a.push(n);return a;}
 for(const r of rs){let i=r.S.indexOf(site);
 if(i<0)continue;
 for(const O of r.bad){let b=site-O[i],bit=1n<<BigInt(j++);mask|=bit;
 for(const q of new Set(O.flatMap(x=>factors(b+x))))m.set(q,(m.get(q)||0n)|bit);}}
 const L=[...m].map(([q,z])=>[BigInt(q),z]).sort((a,b)=>Number(a[0]-b[0]));
 const eps=Array.from({length:j},(_,i)=>L.filter(([q,z])=>z>>BigInt(i)&1n));
 let best=null,seen=new Map();
 function go(z,p){if(best!==null&&p>=best)return;if(z===mask){best=p;return}
 let old=seen.get(z);if(old!==undefined&&old<=p)return;seen.set(z,p);
 let opts=null;for(let i=0;i<j;i++)if(!(z>>BigInt(i)&1n)){
 const C=eps[i].filter(([q,b])=>best===null||q*p<best);
 if(!C.length)return;if(opts===null||C.length<opts.length)opts=C;}
 for(const [q,b] of opts)go(z|b,p*q);}
 go(0n,1n);return best;
}
const A=rows.find(r=>r.p===435817),B2=rows.find(r=>r.p===435859);
const both=A.S.filter(x=>B2.S.includes(x)).map(x=>[x,solveBlock([A,B2],x)]);
const values=both.map(x=>Number(x[1])).sort((a,b)=>a-b);
if(values.join()!==[24769,244001,674591,1109811,...Array(11).fill(11468047),...Array(5).fill(12817229),34404141].join())throw Error("order stats");
for(const r of rows.filter(r=>r!==A&&r!==B2)){
 const a=r.S.map(x=>Number(solveBlock([r],x))).sort((a,b)=>a-b);
 if(a.length<25||a[24]>59)throw Error("isolated");
}
for(const [r,o] of [[A,B2],[B2,A]])for(const x of r.S.filter(x=>!o.S.includes(x)))
 if(solveBlock([r],x)!==11468047n)throw Error("exclusive");
if(solveBlock([B2],435647)!==34404141n)throw Error("last site");
```

## Three structural comparisons
* [Wheel ambiguity block anchoring](https://github.com/eliottcassidy2000/math/blob/41911d1fb6bb66df134de2b97c2298d06ccf4fdc17/research/gilbreath-wheel-ambiguity-block-mixed-prime-composite-optimum.md) distinguishes physical shared witness sites from independent arithmetic prime coordinates. Here exactly 21 physical crossover sites are available, causing a sharp one-success jump at the 21st erasure.
* [Selfridge K4 shared-color budgets](https://github.com/eliottcassidy2000/math/blob/e153c5eb5cf89db0e310362451035b90f19a2d7e/research/selfridge-optimal-rectangle-banks-k4-double-edge-coloring.md) count logical reports separately from actual reads; this certificate similarly distinguishes one composite report from multiple prime factors.
* [Moore return scalar determinant](https://github.com/eliottcassidy2000/math/blob/00c0bce843ebbcd53ea44ac3d01ac573da81ba40/research/moore-pentagon-spanning-tree-count-return-partition.md) is another precise arithmetic order-statistic read that retains a shared local mark, but composite modulus minimizes a product cover rather than a determinant.

This is a full erasure-budget frontier only for the given hundred planted panels; it does not establish the infinite Gilbreath conjecture.
