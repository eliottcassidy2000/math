# A dyadic two-mark contact seam can pay two extra reads for one erasure

In the [strict generic Ferrers observer](https://github.com/eliottcassidy2000/math/blob/876bd74f70cd3240db557205ce4fed3a6617db53/research/mondrian-ferrers-seam-direct-four-query-tree-and-dyadic-family.md), there are two marked positions in n=2^t slots. One physical contact query is “exactly j marks in the first k slots?”, with 1≤k<n and j∈{0,1,2}. The clean adaptive cost is 2t−1. Here a flagged erasure consumes a query, and **the same physical query cannot be repeated**.

**Sharp law:** the one-erasure adaptive optimum is 4 for n=4, 6 for n=8, and **2t+1 for every t≥4**. Thus the small seam behavior (+1) does not persist. At n≥16, the larger observer has a genuine two-read erasure surcharge, even with feedback. This is not the threshold-only observer, for which [one erasure is impossible](https://github.com/eliottcassidy2000/math/blob/c625d4180aed1df297d3b981fd4ffa037ee9d35d/research/heraclitus_mondrian_ferrers_dyadic_threshold_contact_gap.md).

## Why a single extra read cannot work at n≥16

Write n=2h. If one mark is independently known to lie in each of two fixed disjoint consecutive blocks of sizes a,b, any contact query tests at most one block. An adversary keeps at least half the candidate positions of the queried mark each time. Therefore the subproblem needs at least ceil(log₂ a)+ceil(log₂ b) informative nonerased reports, plus one if a flagged erasure remains available.

In a clean 2t−1-read tree, both branches of the first query can have at most h² states. In a hypothetical 2t-read tree with one erasure, precisely the same bound holds on the two **nonerased** first branches: an adversary can erase a subsequent query, leaving at most 2t−2 binary answers. Thus the cardinality of the yes branch must lie between h²−h and h² because the total is binom(2h,2)=2h²−h.

- A query asking for exactly one mark at cut k has yes size k(2h−k). If k≠h, the balancing requirement forces both block sizes to be strictly larger than h/2, and one to be larger than h. Indeed a block ≤h/2 would give product ≤3h²/4<h²−h for h≥8. Its yes branch is the independent two-mark subproblem and costs at least (t−1)+t clean, or 2t with an erasure left. Both contradict the corresponding remaining budget.
- Any first query asking for zero or two marks is equivalent to asking whether both are in a particular end block of size s, with yes size binom(s,2). The balancing requirement forces h<s<3h/2: binom(h,2)<h²−h and binom(3h/2,2)>h² for h≥8. Its no branch contains all pairs split between the two blocks of sizes s,2h−s. The same independent search lower bound applies.

Consequently **exactly one in the first half** is the only possible first query in either putative tree. Erase it in the 2t-read tree. This leaves the full original uncertainty and only 2t−1 clean reads, but the unique necessary first query has already been consumed. That is impossible. The proof is about the identity of the missing report, not just the number of binary transcripts.

## Matching strategy

Start by asking exactly one in the first half. If this is erased, ask the zero and two contacts at that same cut as needed (distinct physical reports); they recover the three-way outcome. Then finish with at most 2t−2 clean reads, for total ≤2t+1. In a split, search each half independently. In a nonsplit, identify the containing half and recurse. An erasure while identifying that half is repaired by its complementary count contact. During a split's binary search, each threshold likewise has a distinct complementary count contact within the two remaining possibilities. Inductively, if the erasure has not yet happened and both marks are in one half, the two midpoint answers and the recursive bound cost at most 2+(2(t−1)+1)=2t+1. All these contingency reads are at cuts unused in the current subproblem or are distinct counts at the erased cut.

The two small cases have the lower bound ceil(log₂ binom(n,2))+1 from erasing the first query. The exact replay below attains it (first ask count zero at k=1 for n=4, or at k=2 for n=8). It also independently tests n=16 and n=32. The structural proof, not a finite cutoff, covers t≥4.

Archive comparisons: [the Ferrers antidiagonal flip cover](https://github.com/eliottcassidy2000/math/blob/ddb9b8223e0844638053fad8ccd1dd0b6f04b1fc/research/mondrian-ferrers-path-fixed-banks-and-four-read-width-tree.md) separates fixed coverage from choosing a first read; [the distinct-read erasure seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/erasure-seam-cycle-threshold.md) keeps the erased physical label rather than allowing a reread; the [ordered sunflower frontier](https://github.com/eliottcassidy2000/math/blob/8f826b180b1177a22df9ea843a7e65ba60d91e2e/research/weil-sunflower-two-batch-gap-any-disjoint-petal-count.md) separates a transcript lower bound from a realizable first batch. No claim about contacts with ties, exact lengths, or prime gaps.

```js
const run=()=>{
function solve(n){const P=[];for(let a=1;a<=n;a++)for(let b=a+1;b<=n;b++)P.push([a,b]);const Q=[];for(let i=1;i<n;i++)for(let j=0;j<=2;j++){let b=0n;P.forEach(([x,y],k)=>{if(+(x<=i)+ +(y<=i)===j)b|=1n<<BigInt(k);});if(b)Q.push([i,j,b]);}
const pc=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};let start=(1n<<BigInt(P.length))-1n, memo=new Map(),calls=0;
function f(C,d,e,ban=-1){if(C&&(C&(C-1n))===0n)return -2; const m=pc(C);if(d<=e||m>2**(d-e))return -1;const key=C.toString(16)+"|"+d+"|"+e+"|"+ban;if(memo.has(key))return memo.get(key);
 const A=[];for(let q=0;q<Q.length;q++)if(q!==ban){const x=C&Q[q][2],y=C^x,s=pc(x);if(s&&s<m&&Math.max(s,m-s)<=2**(d-e-1))A.push([q,x,y,Math.max(s,m-s)]);}
 A.sort((a,b)=>a[3]-b[3]);calls++;
 for(const [q,x,y] of A)if(f(x,d-1,e,ban)!==-1&&f(y,d-1,e,ban)!==-1&&(!e||f(C,d-1,0,q)!==-1)){memo.set(key,q);return q;}
 memo.set(key,-1);return -1;
}
const ub=2*Math.log2(n)+1;
const runs=[];for(let B=Math.ceil(Math.log2(P.length))+1;B<=ub;B++){const q=f(start,B,1);runs.push([B,q>=0?Q[q].slice(0,2):q,calls]);if(q>=0)break;}
return runs;}
return [4,8,16,32].map(n=>[n,solve(n)]);
};
const out=run();
if(String(out.map(([n,a])=>a.at(-1)[0]))!=="4,6,9,11" ||
   out.some(([n,a])=>!Array.isArray(a.at(-1)[1])||a.slice(0,-1).some(r=>r[1]!==-1)))throw "erasure depths";
```
