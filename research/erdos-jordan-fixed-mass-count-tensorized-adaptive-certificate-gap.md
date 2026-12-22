# Tensorized Jordan-rank decision-tree gaps on fixed mass/count blocks

Dec. 22 2026. Combines [Shannon's infinite unknown-partition gap](https://github.com/eliottcassidy2000/math/blob/8b7282dae8c9d11ef50af4914e50a54dc59c262c/research/shannon-a000568-infinite-adaptive-certificate-gap.md) with [Hadamard's separated-rank shape enumerator](https://github.com/eliottcassidy2000/math/blob/73943674f47e75202e1cf2c628b4fbe3cd56cc05/research/hadamard-jordan-rank-distance-separated-certificate-all-gap-generating-series.md), and the exact cover/certificate distinction. The new object is a fixed-mass, fixed-count **promised family** with a genuinely unbounded adaptive-vs-local gap, not an improved unrestricted asymptotic constant.

## The seven-point Ferrers gadget

All partitions of 11 into four positive blocks of size at most 5 (there are seven) give the following three nonconstant rank coordinates R(k)=sum(max(lambda_i-k,0)). R(1)=7 and all ranks ≥5 are zero.

|name|partition|R(2),R(3),R(4)|certifying coordinate(s)|
|---|---|---|---|
|A|1,1,4,5|5,3,1|x|
|B|1,2,3,5|4,2,1|x,z|
|C|1,2,4,4|4,2,0|y,z|
|D|1,3,3,4|4,1,0|x,y|
|E|2,2,2,5|3,2,1|x,y|
|F|2,2,3,4|3,1,0|x,y|
|G|2,3,3,3|3,0,0|y|

Thus every specified target certifies in at most two reads, and the worst known-target cost is exactly two. Adaptive unknown recovery needs three: if the first query is x, choose C, whose y and z can be changed separately by D and B. If first is y choose B, whose x and z can be changed separately by E and C. If first is z choose D, whose x and y can be changed separately by F and C. In each example the initial read is not one of the two mandatory single-coordinate distinctions. Hence worst-case ≥3; reading all coordinates attains it. This is not information-counting: all three coordinates have three or more possible responses but the concrete singleton alternatives obstruct any two-read tree.

## Exact product with all sizes legitimate Jordan partitions

For g≥1 let each gadget independently choose one of the seven partitions above. For gadget i=0,...,g-1, add 5i to each of its four block sizes, then collect all block sizes as one partition. All resulting 7^g distinct partitions have the *same* dimension

    n_g = sum_i (11+20i) = 10g^2+g,

and four g positive blocks. Every physical rank belongs to at most one informative gadget. Indeed R(k) from a shifted gadget is zero above its maximum possible size and is mass−4k below its minimum possible size. These quantities are independent of the gadget's choice because both mass and count are fixed. Inside gadget i the only varying ranks are 5i+2,5i+3,5i+4; subtract the known contributions of every other gadget to recover its coordinate.

Consequently the exact maximum specified-target certificate cost **within this product promise** is 2g (choose one hard target in each gadget). The optimal adaptive clean recovery is exactly 3g. Upper: read all three coordinates per gadget. Lower: on every first informative query into a previously uncommitted gadget, choose and commit to its corresponding hard row B,C,D above; all other gadgets can still be selected independently. The first read is wasted as a discriminator against the two singleton alternatives in that committed gadget. Thus every gadget costs at least three successful reads, even with arbitrary interleaving. This gives an unbounded difference g=Theta(sqrt(n_g)) on actual rank tapes, not a synthetic unconstrained table. For unrestricted partitions A(n_g)≥3g, which does NOT improve the known sqrt(2n) leading lower constant; the certificate ceiling 2g is only for this explicitly known promise.

## Shared silent lies and erasures

Let t≥0 count silent erroneous scalar responses, e announced erasures, and give each varying row at least 2t+e+1 distinct copies. Let q=2t+e+1. The worst known-target fixed certificate costs exactly 2qg and the universal fixed recovery costs 3qg (there are singleton rival pairs at each informative coordinate). For adaptive recovery on the promise,

    e+(2t+3)g+t ≤ A_g(t,e) ≤ e+3(t+1)g+t.

Lower proof: follow the clean first-read adversary above up to (2t+3)g−1 successful answers, committing each gadget on its first informative read and choosing any hard target for still-unqueried gadgets. Since the first committed read in each gadget is distinct from its two mandatory rows, this transcript has some mandatory row read at most t times (otherwise each gadget would have 1+2(t+1) successes). A singleton alternative in that gadget differs there alone. Spend all remaining announced erasures, then imitate the singleton at that coordinate for up to t further successful reads, answering baseline elsewhere. The transcript is within t silent errors of both valid promised partitions; another success is required. Count all e erasures and t+1 final successes. Upper: acquire a (t+1)-cover of all 3g informative independent scalar read sites, resolve discrepancies by certifying one value and discarding corrupted reads as in the [general mixed-fault law](https://github.com/eliottcassidy2000/math/blob/c2b51934cd61fd608d3427ae7ab6e5d6782e841a/research/erdos-arbitrary-support-noisy-tuple-online-cover-tournament-two-deletion.md); that upper did not require singleton alternatives. The exact multi-gadget noisy optimum is open.

At g=1 exhaustive candidate-distance minimax gives e+3(t+1) for (t,e)=(0,0),(1,0),(1,1),(2,0),(2,1),(3,0): the lower bound is attained in these finite games, not asserted for every t,e.

## New unrestricted robust lower along Shannon's infinite gap dimensions

For d=2s and n=2(s+1)^2−1, Shannon's explicit clean construction provides a partition with d individually mandatory ranks {1,...,d}, and for each k in that set a different partition of the same mass with d mandatory ranks *excluding k*. If the first successful query is outside the set, choose the first partition; otherwise choose the corresponding shifted staircase. Either way the first successful physical rank read is not one of the d mandatory ranks. With t silent lies and e erasures, apply the same deficiency adversary at (t+1)d successful answers (one short of the wasted read plus (t+1)d mandatory reads), then spend e remaining erasures and mimic for t successful reads. Thus

    unrestricted A(n,t,e) ≥ e+(t+1)d+t+1.

This strictly strengthens the common-baseline robust lower by one on every such n and every t,e with sufficient physical copies. It does not assert an unrestricted sharp upper or resolve an Erdős problem.

## Replay of the seven-point noisy gadget

```js
function noisyGadget(t,e){
 const R=[[5,3,1],[4,2,1],[4,2,0],[4,1,0],[3,2,1],[3,1,0],[3,0,0]],M=2*t+e+1, memo=new Map();
 function f(C,A,z){if(C.filter(x=>x<=t).length<=1)return 0;if(A.every(x=>!x))return Infinity;let key=C+":"+A+":"+z;if(memo.has(key))return memo.get(key);let b=Infinity;for(let i=0;i<3;i++)if(A[i]){let a=A.slice();a[i]--;let v=0;let vals=[...new Set(R.map(x=>x[i])),99];for(let x of vals){let c=C.map((y,j)=>Math.min(t+1,y+(R[j][i]!==x)));if(c.some(x=>x<=t))v=Math.max(v,1+f(c,a,z));if(v>=b)break}if(z&&v<b)v=Math.max(v,1+f(C,a,z-1));b=Math.min(b,v)}memo.set(key,b);return b}
 return [t,e,f(R.map(()=>0),[M,M,M],e),memo.size]
}
console.log([noisyGadget(0,0),noisyGadget(1,0),noisyGadget(1,1),noisyGadget(2,0),noisyGadget(2,1),noisyGadget(3,0)]);
```

Candidate mismatch counts are capped at t+1, each physical name used once, and a single arbitrary outside-alphabet value represents every response disagreeing with all candidates. Known erasure consumes a name without changing mismatch counts. These are exact finite minimax values.

## Three historical crosswalks

- [March S20gh recursive tiling decomposition](https://github.com/eliottcassidy2000/math/commit/1b6e92953c363990d65358caa2bfe45922ec6a4b): partitions a marked staircase into disjoint skip-level bands. Here rank windows partition into independent block supports because the mass and block count of each shifted slice stay fixed.
- [S686 arc-interaction graph](https://github.com/eliottcassidy2000/math/commit/51848cb9ce1bfb44bc1d5dac248d46ef8d0b4471): distinguishes mere disjoint marks from genuine vanishing interactions. Our no-cross-talk statement follows from the actual rank formula, not counting distinct rows alone.
- [Gilbreath ternary tensor Ferrers shelters](https://github.com/eliottcassidy2000/math/commit/943d7217eb67228434d472f0d6c94a40dca5943b): exact tensor factorization is useful only with a common coordinate ledger. Here every local decision tree is an actual tensor factor; unlike prime adjacency, the outside mass and count are pinned exactly.

The analogue sought for Gilbreath is a family of independent finite gap packets retaining a common endpoint and exact boundary ranks, not unrelated admissible gap words. That prime-adjacency bottleneck remains open.
