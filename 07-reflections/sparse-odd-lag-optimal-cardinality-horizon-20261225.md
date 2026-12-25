# Optimal sparse odd-lag banks: exact cardinality versus physical horizon

Extends [phase-optimal consecutive odd-lag bank](https://github.com/eliottcassidy2000/each-problem/commit/224f89bf146a3644833a86c904fcb465f905aa88) for the synchronized-pairs correction events. This is an exact selection of **which lags to read** at a given horizon, separate from boundary/mismatch mass on physical trajectories.

For growth threshold beta<2 and desired guaranteed event probability gamma>=0 with gamma<1-beta/2, write R=2(1-gamma)/beta. A candidate lag j has phase u_j=3^j/2^floor(log₂3^j) in [1,2). By the cited correction-event lemma, a chosen nonempty bank guarantees some lag with probability >=gamma at all starting phases if its maximum circular ratio gap is <=R. Strict <R is needed for a strictly positive guarantee when gamma=0. This is exact for the phase-only lower-bound model, not necessarily the actual probabilities.

## Optimal cardinality and exact finite greedy

The product of all N circular gaps is 2, so R^N>=2 (strict > for strict gap) is necessary. Since log₂3 is irrational, dense phase points can approximate the equispaced N-gon to any accuracy; for strict R^N>2 this suffices. Thus the global minimum cardinality is the smallest N satisfying that strict inequality (or weak if an exact fit is theoretically permissible). In our three rational thresholds R no equality R^N=2 occurs.

For a finite horizon L, sort all L available phase points, then append a doubled copy. Fix any selected starting index i. Greedily jump to the furthest following point with ratio <=R (respecting strictness). Once the copy i+L is within reach, close the circle. If the jump cannot progress, the given root is impossible. This greedy is optimal for each root: after a given number of jumps its reached index is at least that of any other feasible walk, by induction since increasing the current point increases the next allowable endpoint. Any optimal circular subset has a root among the L points, so minimizing greedy counts over roots is the exact global finite optimum. A two-pointer pass computes all farthest successors because they are nondecreasing. Then evaluating each root costs O(L N) in a bank of N jumps (or use binary lifting O(L log L) generally). The only arithmetic needed for feasibility is comparison of rational powers of 3 and 2.

## Exact cutoffs at beta=19/10

| required gamma | phase ratio R | unconstrained minimum cardinality | shortest consecutive horizon | first horizon achieving minimum cardinality | minimum at previous horizon |
|---|---|---:|---:|---:|---:|
| strictly positive | 20/19 (strict) |14|29|249|15|
| .025 |39/38|27|41|3535|28|
| .035 |193/190|45|53|335|46|

The 14-lag bank in horizon 249 is (sorted by phase order, not time):
```
0,248,190,132,74,16,211,153,95,37,232,174,116,58
```
Its lower probability guarantee is about .0012646253. The 45-lag bank in horizon335 gives .03502600736, and the 27-lag bank in horizon3535 gives .02502595524. The smallest-cardinality bank can therefore be a poor choice for finite physical boundaries: a lag horizon of 3535 costs greatly more than 41 if target reachability deteriorates. The finite greedy can instead find the cardinality-horizon Pareto frontier at any fixed gamma. This distinction is not resolved by Markov or a mean multiplicity inequality.

There is also a simple asymptotic per-lag **phase average** of the positive-part bound for contiguous banks. Put x equal to a phase coordinate modulo 1. The normalized multiplicative successor distances are equidistributed by the irrational rotation. Thus the minimum over x of the normalized expected-multiplicity lower bound has limit
```
integral_0^1 (1-(beta/2)2^u)_+ du
= (log(2/beta)-1+beta/2)/log 2    (1<=beta<2).
```
Uniformity follows from the usual interval discrepancy of irrational rotation (geometric sums of fixed Fourier modes, plus approximation), and bounded variation of the hinge. The maximum over input phases is bounded by the same integral plus vanishing discrepancy. For beta close to 2 this is quadratic in the short gap 1-beta/2: ~(1-beta/2)^2/(2 log 2). Thus the budget for event *multiplicity* grows quadratically with proximity to the limiting growth factor two, not just the inverse gap needed for one covering opportunity. These are lower-bound phase statistics, not the actual event distribution.

## Exact replay (BigInt)
```js
function phases(L){let x=1n;let a=[];for(let j=0;j<L;j++){a.push({j,p:x,q:1n<<BigInt(x.toString(2).length-1)});x*=3n}return a.sort((a,b)=>a.p*b.q<b.p*a.q?-1:a.p*b.q>b.p*a.q?1:0)}
function bestBank(L,rn,rd,strict=false){let a=phases(L),b=a.concat(a.map(x=>({...x,p:2n*x.p}))),ok=(i,j)=>{let d=b[j].p*b[i].q*rd-rn*b[j].q*b[i].p;return strict?d<0n:d<=0n};
let next=[],j=0;for(let i=0;i<2*L;i++){if(j<i)j=i;while(j+1<2*L&&ok(i,j+1))j++;next[i]=j}
let best=null;for(let i=0;i<L;i++){let k=i,path=[i];while(next[k]>k&&next[k]<i+L){k=next[k];path.push(k)}if(next[k]>=i+L&&(!best||path.length<best.length))best=path.map(u=>b[u].j)}return best
}

for(const [rn,rd,strict,L,N] of [[20n,19n,true,249,14],[39n,38n,false,3535,27],[193n,190n,false,335,45]]){
 const bank=bestBank(L,rn,rd,strict),prev=bestBank(L-1,rn,rd,strict);
 if(bank.length!==N||prev.length!==N+1)throw Error("boundary");
 if(rn**BigInt(N-1)>=2n*rd**BigInt(N-1))throw Error("lower");
 if(rn**BigInt(N)<=2n*rd**BigInt(N))throw Error("strict");
 console.log(L,N,bank);
}
```

## Historical bridge
[Slater's steps/gaps problem (1967)](https://doi.org/10.1017/S0305004100042195) concerns the ordered rotation chart; here the retained integer lag is essential for physical injection, and the additional greedy selects a subsequence rather than deleting marks. [Critical signed interval collar](https://github.com/eliottcassidy2000/math/commit/4bcb379630a49b4bfc70f0743d057abb68c64548) uses largest gaps reciprocally; [sampled verifier cadence](https://github.com/eliottcassidy2000/math/commit/f4d4d600686fdf8ed87e274804c61ef217b9f192) shows why a rare long-lag choice can carry a very different physical boundary. [Largest-anchor contact compiler](https://github.com/eliottcassidy2000/math/commit/0f445ed0a93ce715d9e39c691480d66e12c2ba7d) similarly separates candidate addresses from true common contact. No claimed chained growth or global descent.
