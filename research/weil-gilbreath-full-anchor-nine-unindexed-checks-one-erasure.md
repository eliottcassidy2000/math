# Nine unindexed checks pin the wheel anchor after any one erasure

Extend the [zero-fault mixed frontier](https://github.com/eliottcassidy2000/math/blob/5d27ea698ddef85119c6661c72f2bff5eb819162/research/gilbreath-peak-mixed-arithmetic-frontier.md) and [the seven-check bank for rejecting just the expensive assignment](https://github.com/eliottcassidy2000/math/blob/a12eb398f619442e332d17099b8124ed43c250ee/research/lagrange-gilbreath-factor-plus-prime-repair-peak-and-erasure.md). In the 2,909 two-anchor wheel, **exactly nine distinct unindexed observations** are needed to pin 14,957,633 at rank 968,185 and still pin it if any one observation is omitted. The optimal bank is unique. Two erasures are impossible in this observation model, as is correcting one arbitrary wrong membership report between the actual word and all wrong-rank words.

The three negative observations are:
```
14957561 = 3307 * 4523
14957581 = 3433 * 4357
14957741 = 3167 * 4723
```
The six positive observations are **14,957,573; 14,957,633; 14,957,653; 14,957,681; 14,957,729; 14,957,737**. An unindexed positive confirms that the prime occurs somewhere in the fixed interval, not that it occupies its actual rank. Neither a single omitted report nor the mere fact that a named candidate is prime can be handled by imposing its rank without evidence.

## Exact proof by minimal discrepancy sets

The forced ranks 968,183 and 968,209 isolate the local block. Between them are 25 interior ranks and 35 candidate values: 25 actual primes and 10 other wheel values. Build the exact menus by the forward earliest and backward latest passes and match each indexed mod-4 ending. Use the *smallest* prime divisor when filtering the wheel; retaining a later larger divisor would accidentally admit candidates with an already excluded small divisor.

For any complete increasing rival tape define its discrepancy set of candidate locations: included composites plus omitted actual primes. An unindexed bank excludes that tape iff it intersects this set. With one erased check the intersection must contain at least two locations. Enumerating the three wrong assignments produces **35,392** distinct wrong tapes, with the same number of distinct discrepancy sets and **171** inclusion-minimal sets. There are exactly these twelve minimal two-element discrepancies:
```
14957561 14957737
14957561 14957729
14957561 14957681
14957561 14957653
14957561 14957633
14957581 14957737
14957581 14957729
14957581 14957681
14957581 14957653
14957581 14957633
14957633 14957741
14957573 14957741
```
Both locations of every such pair are forced, so their union gives the nine-element lower bound and uniqueness without branching over candidate banks. Checking all 171 minimal sets shows that this union indeed meets each in at least two places. Any one displayed pair also rules out two erasures by dropping both its observations. For erroneous membership answers rather than missing checks, two opposed tapes at full-answer distance two cannot both be distinguished under one error.

The following verification starts with the exact positive-increasing menus V in the forced block (including endpoints), actual prime list P on the same ranks, and r=2 for rank 968185. Construct V by the [wheel setup](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md), clipping to its earliest/latest interval in each rank, and retaining the specified mod-4 ending.
```js
const U=[...new Set(V.flat())].sort((a,b)=>a-b);
const bit=new Map(U.map((v,i)=>[v,1n<<BigInt(i)]));
const truth=P.reduce((m,v)=>m|bit.get(v),0n);
const masks=new Set();
function walk(i,p,m){
 if(i===V.length){masks.add(m^truth);return;}
 for(const x of V[i])if(x>p&&(i!==2||x!==14957633))
   walk(i+1,x,m|bit.get(x));
}
walk(0,-1,0n);
const wt=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
const min=[];
for(const m of [...masks].sort((a,b)=>wt(a)-wt(b)))
 if(!min.some(n=>(m&n)===n))min.push(m);
const bank=min.filter(m=>wt(m)===2).reduce((x,m)=>x|m,0n);
if(masks.size!==35392 || min.length!==171 || wt(bank)!==9 ||
  min.some(m=>wt(m&bank)<2))throw Error("erasure certificate");
```

Observations outside the forced endpoints cannot eliminate these local replacements, since their left and right sides can be extended by any unchanged exterior completion. The proof is the [named-port intersection rule](https://github.com/eliottcassidy2000/math/blob/753294bb30f9403920e07bcf200b3750b28df3c2/research/fermat-gilbreath-minimum-live-port-basis-at-language-cuts.md) with demand two rather than one, coupled with [rank-free interval observations](https://github.com/eliottcassidy2000/math/blob/50aa69615dbe6003be63637025451e4061f99476/research/weil-gilbreath-lexicographic-trusted-prime-cap-witnesses.md). The [one-error XOR banks](https://github.com/eliottcassidy2000/math/blob/47384c3d62a71eb4f7e9844b5bc1f9d71a718c94/research/weil-gilbreath-indexed-anchor-optimal-single-fault-parity-reads.md) use indexed inputs and hence a different set of admissible observations. This pins one rank on the finite panel, not a minimax statement about peak fold width or a prime-gap theorem.

## Full-block erasure audit: a two-clause residual certificate

[Hadamard’s full-block 23-check replay](https://github.com/eliottcassidy2000/math/blob/b2d04fe1ea8735956a96795f652cb01cf42bc31c/research/hadamard-gilbreath-full-block-one-erasure-23.js) is independently recovered by the same discrepancy-set enumeration. Count every tape other than the actual tape, rather than only wrong anchors at rank 968,185. There are 41,031 rival tapes and 181 minimal discrepancies. The 29 two-location discrepancies force these **22** checks:
```
14957561 14957573 14957581 14957633 14957653 14957681 14957729 14957737 14957741 14957759 14957771 14957801 14957809 14957821 14957837 14957849 14957947 14958007 14958103 14958107 14958127 14958131
```
Subtract their contribution from each demand of two, discard the demands that are already paid, and discard a residual demand when another demands at least as much on a subset of its sites. The complete residual system is just these two clauses, each requiring one additional check:
```
{14957827, 14957863, 14957897}
{14957827, 14957863, 14957893}.
```
Thus 23 is necessary and sufficient, and the final check is forced to one of two alternatives, **14,957,827** (composite) or **14,957,863** (prime), for a 23-check optimum. That is 14 positive plus 9 composite, or 15 positive plus 8 composite. The residual clauses are a compact lower and upper certificate of the final search, not a new width bound.

To replay, in the recursion omit the restriction at rank 2 and retain only terminal masks m different from truth. After forming min and the union of its size-two masks F, put demand 2−wt(m&F) on the mask m outside F whenever that demand is positive. Remove equal duplicates and dominated (mask, demand) pairs as above. The two clauses are the exact output.
