# A nondyadic repair split built from dyadic physical cells

Continue [Euler's bounded-feedback theorem](https://github.com/eliottcassidy2000/math/blob/40380e5b80e132559a1e12d51bcc9c09bb1d8a7b/research/gilbreath-two-audit-bounded-feedback-batch-tradeoff.md). Preserve the same overlapping first audit panel. On the hard branch one audit failed, the lie is spent, and the L=N/2=2^m candidate slots are consecutive (with an audit-failure dummy at an endpoint). Each new physical dyadic comparison asks whether the suspect path edge is in its interval; the dummy gives the empty shift.

**Two repair batches take exactly 23 extra reads at N=1024**, versus 24 by splitting the binary depth as 4+5. More generally with L=2^(2t+1) and t≥3, set b=2^(t−2). The two-round cost is at most
```
ceil(L/(12b)) + 3b  = ceil(2^(t+1)/3) + 3·2^(t−2).
```
This meets the signature lower bound ceil(sqrt L) for t=3,4,5,6,7,8, giving 12,23,46,91,182,363. The all-t formula is an upper bound, not a general equality.

## The first repair batch

Put k=ceil(L/(12b)). Split the first half of the L suspect slots into k consecutive blocks as evenly as possible, each of size at most 6b. Copy the partition on the other half. Query k windows of length L/2 starting at the k boundaries at the beginnings of the first-half blocks. The 2k mirrored blocks have distinct signatures: increasing prefixes, decreasing suffixes, and the empty final block. Thus 11 queries suffice for the first repair at L=512. Reflect if needed to put the dummy at the end; no query reads it. All windows have dyadic lengths.

## The second repair batch: splice two chord matchings

On 6b positions numbered 0,…,6b−1, use each pair as the half-open interval from its lower to its higher endpoint. Start with opposite pairs within [0,4b) (length 2b) and within [4b,6b) (length b). Replace
```
(b,3b), (4b,5b)  ->  (3b,4b), (b,5b).
```
The resulting lengths b,2b,4b are all dyadic; there are 3b queries. This matching separates all 6b positions, with an empty signature at the last. To see it, two equal signatures would give a nonempty proper cyclic interval of endpoints closed under the matching. If it or its complement lies wholly in one block, it must avoid switched endpoints and hence would already be closed under the opposite pairing in that block, which is impossible. Otherwise there is one interior cut in each block. In the first block the original opposite pairs crossing an interior cut number min(j,4b−j), where j is the cut position within that block. When this count is one, the crossing pair touches the first or last endpoint and is not the swapped pair, since b≥2. At every cut there is therefore an unchanged crossing pair. This contradicts closure.

A smaller surviving block can be embedded in a window of 6b slots: extra slots are known nonsuspects. If the selected child contains the dummy, place that dummy at the unqueried final slot and pad on the left (or reflect the whole picture). This child is at the end of the first partition, so the required slots exist. If it does not contain the dummy, use padding in the full prime block as needed. This does not add any virtual queries: all reported intervals have their endpoints inside the full physical tape, and parts outside the live block affect no candidate signature. For L=512, surviving blocks have 23 or 24 slots; the 12 interval queries above therefore finish.

For the lower bound, any k_1 first-repair intervals produce at most 2k_1 signatures, so some child has at least L/(2k_1) candidates. If at most k_2 probes remain then 2k_2≥L/(2k_1), hence k_1+k_2≥sqrt L. At L=512 the 11+12 construction proves the exact integer bound. The matching signatures were directly checked at every power-of-two b from 2 through 256; the argument applies for all b≥2 powers of two.

This uses the fixed audit panel and optimizes only its identified, spent-lie repair. It does not remove the relative-sign read in the [different Gray-layer panel](https://github.com/eliottcassidy2000/math/blob/b948f05293f84cdc34adaae09c4a201df1200a32/research/gilbreath-gray-cycle-bounded-round-cross-read-tariff.md), nor does it establish prime-gap heights or a mismatch supply theorem.
 

## Exact nondivisible costs with three and four feedback batches

The [independent general two-round optimum](https://github.com/eliottcassidy2000/math/blob/0dc86595a4f6d3e378c9fa8e5e6d38067296e469/research/gilbreath-dyadic-interval-banks-nonuniform-rounds.md) uses a different interval bank with lengths 2 and 4 in the last round. Our 11-window opening instead gives 22 contiguous signature classes of sizes 23 or 24, the most even possible positive sizes.

The 512-suspect construction gives three sharp cases with *more* rounds. Use ordinary equal dyadic splits in the earlier rounds and the new 23-read, two-round bank on each remaining size-512 branch:
- m=13, r=3: split off 4 bits at cost 8, then 23, giving **31** (the binary-only upper was 32).
- m=14, r=3: split off 5 bits at cost 16, then 23, giving **39** (was 40).
- m=17, r=4: split off 4 bits in each of two rounds at costs 8+8, then 23, giving **39** (was 40).

For the matching lower bounds use the product of max(1,2k_i) on the largest-signature branch. At these budgets one can split any nonzero round with k_i≥2 across unused rounds without decreasing the product. If there are fewer total reads than rounds, the product is trivially too small. AM–GM then gives sum k_i ≥ r·2^(m/r−1), whose ceilings are exactly 31, 39, 39. These are exact nondivisible cases for the fixed first panel, not an all-round theorem.

Compact replay:
```js
function test(b){
const L=6*b,es=[];
for(let i=0;i<2*b;i++)if(i!==b)es.push([i,i+2*b]);
for(let i=4*b;i<5*b;i++)if(i!==4*b)es.push([i,i+b]);
es.push([3*b,4*b],[b,5*b]);
const keys=new Set();
for(let i=0;i<L;i++) keys.add(es.map(([s,t])=>+(s<=i&&i<t)).join(""));
return [b,es.length,keys.size,es.every(([s,t])=>((t-s)&(t-s-1))===0)];}
for (const b of [2,4,8,16,32,64,128,256]) console.log(test(b));
```
