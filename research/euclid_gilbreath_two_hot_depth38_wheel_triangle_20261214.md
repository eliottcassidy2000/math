# The depth-38 two-hot wheel contains a triangle of interchangeable tests

**Result for H=8.** At most two normalized digits g≥4, digit cap 8, depth 38 (39 input digits). An arbitrary set of prime tests forces a binary apex if and only if it contains all of {3,5,7,23} and at least **two** of {11,13,17}. Thus there are exactly three inclusion-minimal wheels. In particular, the initial wheel through 23 is neither necessary nor the unique smallest sufficient bank. This is for the bounded wheel model; it does not assume those digit words occur on the prime tape.

Input: [Kantor's depth-38 failure witness for 23](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290) and [Ramanujan's sparse sufficient wheel](https://github.com/eliottcassidy2000/abstract-structures/commit/588c350ec8fb23a2f61542841e0f653653b19f21). The new distinction is that 11 and 13 are not individually necessary: together with 17 they form a vertex-cover-of-a-triangle condition.

Use [Kantor's canonical bad-parent search](https://github.com/eliottcassidy2000/math/blob/5e701b0065ba15aa941be643e3864193dca92290/04-computation/gilbreath_sparse_hot_quotas_and_essential_primes_20261214.js). Run it only with tests {3,5,7,23} enforced, then compute the full prime-exhaustion set for each survivor using the actual offsets. This lists 5,092 bad words at depth 38 in 1,502,775 visits without a search cap being reached. The minimal exhaustion sets of those surviving words are exactly {11,13}, {11,17}, {13,17}. Their exact multiplicities are 174,46,2, respectively. Every other exhaustion set contains one of those pairs. Larger primes cannot intervene because there are only 40 offsets, and 2 never exhausts the all-even physical offset sites.

The following words have only the named exhaustion set, giving explicit necessity (also useful independent checks of the enumeration).
```
3        000301103213114400030330303313022203033
5        202122013132131202212223131013104021802
7        012021012322212021201322212021024322812
23       010132122322212021087012310123222123101
11,13    321021232101321312322120210750123212232
11,17    212322132120123210132107801321012321021
13,17    313210123213123210132122232101202108402
```
Each is literal (the search treats reversals separately), gives apex 2 or greater, and has at most two hot digits. The singleton words show four unavoidable vertices. A wheel covers every edge of the remaining triangle exactly when it includes at least two of the three vertices, and no other prime can cover those edges.

**Replay after loading the pinned canonical implementation.** Only the definition of run from that file is needed. The check uses addition of g+1 instead of 2(g+1), which does not change coverage mod any odd prime.
```js
const P=[3,5,7,11,13,17,19,23,29,31,37];
const scan=(H)=>{
 const r=run(0,8000000,[3,5,7,23],38,500000,H,2);
 if(r.nodes>=8000000||r.hits.length>=500000)throw Error("cutoff");
 const masks={};
 for(const w of r.hits){
  let x=0,z=[0];for(const g of w)z.push(x+=1+Number(g));
  const ex=P.filter(p=>new Set(z.map(v=>v%p)).size===p);
  if([11,13,17].filter(p=>ex.includes(p)).length<2)throw Error("uncovered");
  const k=ex.join(",");masks[k]=(masks[k]??0)+1;
 }
 return {nodes:r.nodes,count:r.hits.length,masks};
};
const a=scan(8);
if(a.nodes!==1502775||a.count!==5092||a.masks["11,13"]!==174||
   a.masks["11,17"]!==46||a.masks["13,17"]!==2)throw Error("census");
```

## Raising the ceiling from 8 to 9 attaches one edge to the triangle

At H=9, the same four singletons remain mandatory because the H=8 witnesses still apply. Exactly 5,810 depth-38 words survive the four mandatory tests (2,987,427 canonical visits). Their inclusion-minimal exhaustion sets are now the original three edges **and {11,19}**. Exactly two literal words have this new minimal exhaustion set; one is `321232120123210132197013212223221232101` (apex 2). The three old minimal edges retain multiplicities 182 for {11,13}, 46 for {11,17}, and 2 for {13,17}.

Thus at H=9 the minimal add-on sets are {11,13}, {11,17}, and {13,17,19}. Increasing the gap ceiling changes the proof choice without changing the first binary depth or minimum number of prime tests. In particular dropping 11 now requires three other optional tests instead of just two; there is still no individually mandatory test among 11,13,17,19. Exhaustion sets containing an unlisted larger prime do not help to cover an edge with exactly its named endpoints.

```js
const b=scan(9);
if(b.nodes!==2987427||b.count!==5810||b.masks["11,13"]!==182||
   b.masks["11,17"]!==46||b.masks["13,17"]!==2||b.masks["11,19"]!==2)
 throw Error("H9 census");
```
In the scan loop above replace the uncovered check by:
```js
const triangle=[11,13,17].filter(p=>ex.includes(p)).length>=2;
if(!triangle && !(H===9 && ex.includes(11) && ex.includes(19)))
 throw Error("uncovered");
```
This verifies that every exhaustion set contains at least one declared minimal edge. The size-two exhaustion sets supply the converse.
