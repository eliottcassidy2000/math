# The binary single-high observer is governed by color runs, not latent slot count

Extends [Littlewood's all-weight coarse fault frontier](https://github.com/eliottcassidy2000/math/blob/88bde18e7a77da8872fc112f4c38401ca4045eac/research/littlewood-gilbreath-coarse-all-weights-fault-frontier-and-two-component-count.md) and [Hardy's full single-high fault law](https://github.com/eliottcassidy2000/math/blob/e7f3897a6eb13411376f17f2b467a2c0acf761d2/research/hardy-gilbreath-coarse-single-high-slot-exact-all-fault-budget.md). Let exactly one of K named ordered slots carry a high bit, with arbitrary known binary target f(j) (e.g. apex-zero status calculated from each possible lifted tape). Interval sums or modular interval reports modulo any q>=2 distinguish membership of the high slot; subtract the known base and normalize to the high bit (the read modulus must distinguish the two levels). The true total is known. A physical interval can implement any cyclic candidate arc up to complement, using its nonwrapping representative. Distinct run boundaries can be assigned distinct physical gaps between candidate slots.

Let the cyclic target word have T=2r color transitions (r runs of each color). If it is constant no reads are needed. Otherwise:

1. **Exact clean adaptive binary budget** is ceil(log2(r+1)).
2. **Exact fixed binary fault budget for 1<=d<=2r-1** is rd reads, with required distance d=2t+e+1 for t lies and e erasures. This depends on the number of alternating runs, not the K latent slots, and may be much smaller than the full-word cost ceil(Kd/2).

## Clean adaptive proof
An interval query splits the surviving candidate list into two cyclic arcs in its induced ordering. As in [the Lucas-transitions argument](https://github.com/eliottcassidy2000/math/blob/3662954d835ec6fe437849e7c893fa2bc907cf1b/research/hadamard-gilbreath-binary-apex-adaptive-cycle-lucas-exact-dyadic-lower.md), at most two transitions disappear across both daughters. A binary tree of depth q has at most 2^q-1 internal nodes and leaves have zero transitions, giving r<=2^q-1.

For attainment, partition the actual runs into an arc of 2a+1 successive runs and its complement of 2b+1 runs, a+b=r-1, with |a-b|<=1. Both daughter circular words have 2a and 2b transitions (each end pair has the same color). Choose a query with boundaries between the corresponding candidate runs; recurse on the induced cyclic order. Any circular interval therein is implementable by a physical interval or complement, since the surviving candidates have their inherited order even with removed sites between them. At depth ceil(log2(r+1)) the process reaches monochromatic words. No physical reread occurs: every new split is nonconstant on current candidates, whereas any prior answered interval is constant there.

## Fixed fault proof
For each of the 2r adjacent unlike-colored candidate pairs around the circle, at least d reads must separate the pair. Each interval separates at most two such adjacent pairs. Hence at least rd reads. For the sharp construction place vertices at the 2r transition boundaries, in circular order. For even d=2h, use all unordered boundary pairs at cyclic distances 1..h; for odd d=2h+1, add the antipodal perfect matching at distance r. These are distinct physical intervals (choose a nonwrapping arc for each pair of boundary marks). Edge count rd. Two opposite-color candidate sites are in distinct runs; the transition vertices encountered along the circular arc between the sites form a nonempty proper contiguous block. Each cyclic distance class crosses this block at least twice because a nonempty proper consecutive block is not invariant under any nontrivial cyclic shift: one edge leaves and another enters. In the odd case, the antipodal matching crosses it at least once by the same noninvariance. Thus the two candidate reports differ in at least d places. This certifies all opposite-color pairs, even if many same-color latent slots remain aliased.

The frontier d>=2r needs extra attention to capacities of internal run boundaries and the physical ground; no formula claimed there.

## Example
For uniform base L=2^k-1, the Gilbreath apex of a single pulse is one at even indices and zero at odd indices by Lucas. The cyclic label word has 2^k-2 transitions, r=2^(k-1)-1. Clean binary decision takes k-1 adaptive reads versus k full-index reads. With d<=2^k-3, the fixed binary cost is (2^(k-1)-1)d. This exact complete-latent-domain statement does not assert that all high slots occur on actual consecutive primes.

## Replay
```js
for(let r=1;r<=30;r++)for(let d=1;d<=2*r-1;d++){
 const n=2*r,E=[];
 for(let j=1;j<=Math.floor(d/2);j++)for(let i=0;i<n;i++)E.push([i,(i+j)%n]);
 if(d%2)for(let i=0;i<r;i++)E.push([i,i+r]);
 if(E.length!==r*d||new Set(E.map(([a,b])=>[a,b].sort((x,y)=>x-y).join(','))).size!==E.length)throw Error("size");
 for(let i=0;i<n;i++)for(let len=1;len<n;len++){
  const inside=x=>(x-i+n)%n<len;
  if(E.filter(([a,b])=>inside(a)!==inside(b)).length<d)throw Error("cut");
 }
}
```
This gives a binary-target-sensitive improvement over reconstruction, complementary to the fixed-cycle adaptive obstruction where physical rereads are unavailable because the first stage spent all adjacent ports.
