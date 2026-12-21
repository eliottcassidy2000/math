# K5 sparse strong-border: exact adaptive erasure costs through three erasures

Continue [the ten-adaptive K5 proof and larger bank](https://github.com/eliottcassidy2000/math/blob/87503a92ec0a71f60c1ce8ba8362d60b02916ebb/research/shannon-chan-pak-k5-ten-adaptive-strong-border-query-budget.md) and [Cauchy's K4 erasure replay](https://github.com/eliottcassidy2000/math/blob/481d8f95a3d698a15348c1eccd3f52debb21282a/research/cauchy-chan-pak-k4-sparse-adaptive-erasure-budget.md).

Every read is the normalized mod-four Hamilton bit from a strong order-eleven host, with the same 23,851 physical cross masks (one alternating path subset), and 23,576 nonconstant truth-table representatives. Announced erasures consume one physical attempt and the same physical mask cannot be read again.

**Exact adaptive optimum 10+s for s=0,1,2,3.** A successful query needs ten binary bits to distinguish 1,024 cores; s initial erasures prove the lower bound. The following deterministic greedy policy attains it: on the surviving set G of cores, select the first unused legal mask whose truth column bisects G. After an erasure add that mask to a forbidden list, and leave G unchanged. After a valid bit keep the corresponding half; a successfully read query is then constant on G, so cannot be chosen again by the bisection condition. Erased masks that become constant can likewise be dropped. Keep only active erased masks and number of remaining erasures.

Exact state replay:
s | states checked | distinct candidate sets cached across runs
---|---:|---:
0 | 1023 | 1023
1 | 9789 | 8115
2 | 52340 | 34899
3 | 205829 | 108083

No state failed. The policy needs just the first s+1 balanced column representatives at any candidate set, because at most s active masks can have been erased. Each representative is a distinct physical mask. This is a strictly legal measurement strategy, not repeated access to a stored bit. The earlier decision tree was also checked against direct Hamilton-path DP over all source routes.

## Fixed lower bounds and one-erasure upper bound

For s announced erasures a fixed bank must have minimum Hamming distance at least s+1.
* s=1: at least 12 fixed reads, because deleting one from an 11-probe bank would give a forbidden perfect fixed ten-panel.
* s=2: at least 14 fixed reads, since 1024 disjoint radius-one balls would need 1024·14>2^13 positions in a 13-bit cube.
* s=3: at least 15 fixed reads, by puncturing once to distance at least three.

For one erasure an explicit 18-read fixed bank is available:
    786944,655632,659484,339980,328138,352282,144389,
    337536,8264,10344,787619,525732,394625,199681,
    368652,276608,655409,406528.
The original 14-read bank has 391 pairs at distance one; the four added reads reduce the unresolved counts in turn to 156,54,12,0. All 1024 initial transcripts are distinct by the earlier proof, so this completes distance two. The fixed optimum remains in [12,18], not asserted to equal 18.

## Replay

Run the compiler in the earlier K5 note, which defines full and B (truth vectors y with mask). This replay uses BigInts and the direct popcount; the production replay used an equivalent bit-parallel popcount optimization.

```js
const bank=B, by=new Map(bank.map(v=>[v.mask,v.y])), cache=new Map();
function opts(g,k){if(cache.has(g))return cache.get(g);const a=[];
  for(const v of bank)if(pc(g&v.y)===(1<<(k-1))){a.push(v.mask);if(a.length===10)break}
  cache.set(g,a);return a;}
const expected=[1023,9789,52340,205829];
for(let e=0;e<=3;e++){const memo=new Set();let states=0;
 function walk(g,k,left,ban){
  if(!k)return;const id=g.toString()+"/"+left+"/"+ban.join(",");
  if(memo.has(id))return;memo.add(id);states++;
  const v=opts(g,k).find(x=>!ban.includes(x));if(v===undefined)throw Error("no legal probe");
  const z=g&by.get(v),w=g^z;
  const clean=h=>ban.filter(v=>{const y=h&by.get(v);return y&&y!==h});
  walk(z,k-1,left,clean(z));walk(w,k-1,left,clean(w));
  if(left)walk(g,k,left-1,[...ban,v].sort((a,b)=>a-b));
 }
 walk(full,10,e,[]);if(states!==expected[e])throw Error("state count");
}
```

This is a sharper separation of legal physical query budget from stored one-way summary and from exact count precision. Links: [the six-bit K4 mixed-error budgets](https://github.com/eliottcassidy2000/math/blob/13bb807b21684645fc9297efd3f0b22473e1ac59/research/nemenyi-chan-pak-k4-strong-border-one-lie-and-erasures.md), [Witt missing-digit ledger](https://github.com/eliottcassidy2000/math/blob/main/research/rh-ene-witt-tournament-ghost-and-carry-ledger.md), and [the degree-two marked border wedge](https://github.com/eliottcassidy2000/math/blob/cca3db479645aa5b29c69e7dc47e2cbc78c03f01/research/shannon-chan-pak-strong-border-one-eighth-communication-wedge.md). These erasures are missing reports, not relative matrix-rank noise in the Tate manuscript. No Chan–Pak coverage claim is made.
