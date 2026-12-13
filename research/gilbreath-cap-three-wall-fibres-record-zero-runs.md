# Every binary wall at cap three is an interval hitting problem

Let a=(a_0,a_1,...) take values in {0,1,2,3}, and prescribe a binary left wall w in its adjacent absolute-difference triangle. Everything below holds for finite prefixes of either object and, by taking all prefixes, on the infinite ray. The cap is on the input word, so the whole difference triangle has that same cap.

The marked four-vertex XOR gives the first layer: prescribe the input parity by Newton inversion of w,
```
p_j = XOR_{i submask j} w_i.
```
Indeed the mod-two Pascal transform is its own inverse. There is one remaining independent bit of representation at every input position: call it a **middle mark** when a_j is 1 or 2, as opposed to the extreme values 0 or 3. For either parity the mark chooses exactly one of the two heights. This mark is not another unrooted tournament bit: the same parity can describe either of these two integer tiers.

## Exact fibre theorem

If w is entirely zero, the only completion is all zero. Otherwise let J be the number of initial zeros (possibly zero). Force a_0=...=a_(J−1)=0 and a_J=1. For each zero run of length L starting at k>J, impose
```
for i=1,...,L:   there is a middle mark in [i, i+k−1].
```
An infinite run means all i≥1. These are all the constraints. In particular one can count or sample exact top words using only intervals in the initial row, without evaluating another absolute-difference cell.

**Proof.** Along two successive prescribed wall heights, the required right neighbor has the parity of their XOR. If both wall heights are 1, any even neighbor 0 or 2 is allowed automatically. A leading zero run forces the top zeros by the triangular difference recurrence, and its first odd step forces the first top nonzero value to be 1.

Now take the run beginning at k, preceded by a 1. In row k−1, the L adjacent cells starting at column one are all odd: their own left parity word through L ticks is 1 followed by L−1 zeros. Apply the mod-two triangular inverse on this small cone. The right heights needed when entering and traversing the wall-zero run are 1,0,...,0; this is equivalent to those L odd cells all being 1. If one is 3, the first such exception sends the value 2 down its rim (or sends the entry transition to 2). The odd apex at site i of row k−1 is 3 iff its full length-k top interval consists of extreme values. In one direction an apex equal to the global cap forces the entire support to lie in {0,3}, by propagating the extremes through its first-difference row. In the other, this alphabet is preserved and parity decides between 0 and 3. Thus the required odd 1 is exactly the stated interval hit. At the closing step of the zero run the right parent is odd; it cannot be 3 because its larger support [1,k+L] already contains the certified middle mark of [1,k]. Therefore it is 1 and the closing transition needs no additional constraint. This argument works on a truncated last zero run as well.

The full-cap maximum lemma is essential: at cap 5, a middle mark on a top support does not by itself identify an odd apex as 1.

## Only record zero lengths need fresh constraints

Begin with record J. At a later run k of length L, keep only the windows starting at i=record+1 through L, then increase record to max(record,L). Every smaller starting index is either covered by the forced middle mark at J or was covered by an interval with the same start and a shorter length at an earlier run. The remaining starts and ends both increase strictly as one scans this list. After fixing the prefix, the surviving intervals are inclusion-minimal, hence each is indispensable: mark every free point outside one specified interval and leave that interval unmarked. Every other listed interval then has a mark but the specified one does not.

For length N, count the completions by dynamic programming on the last middle-mark index. A 1 mark replaces the last index by the current index; a 0 mark keeps it. At a right endpoint discard histories whose last mark precedes the interval's left endpoint. The initial prefix contributes one state. This takes O(N²) integer additions and O(N) counts. The all-one cube is the case with no constraints. A single noninitial zero run of length L starting at k has exactly
```
2^(N−k−L) · A_k(k+L−1)
```
completions when the wall is 1 everywhere else, where A_k(m) counts binary words with no k consecutive unmarked positions: A_k(m)=2^m for m<k and A_k(m)=sum_(j=1)^k A_k(m−j) thereafter. In particular a single zero subtracts exactly the fraction 2^(−k) from the all-free cube. [The simultaneous one-mark collapse](https://github.com/eliottcassidy2000/abstract-structures/commit/b4427acff5cafaa3c53711237a9349e2c641b093) identifies the unique removed prefix, which would instead end with a height-two mark.

## An exact threshold for the infinite hidden measure

Fix a prescribed infinite binary parity wall with a first one. Conditional on its forced prefix, sample the remaining middle marks as independent fair bits. Write ΔL_k for the increase in the zero-length record at a run starting at k. Its exact-wall fibre has **positive** product measure iff
```
sum_k ΔL_k · 2^(−k) < infinity.
```
A terminal infinite zero run after a 1 has an infinite record advance and measure zero. The all-zero parity wall also has measure zero.

For sufficiency, every interval-hit event is increasing in the independent marks, so the finite probabilities of intersections are at least the products (positive association for independent Bernoulli marks; obtained by conditioning on one bit at a time). An interval of length k fails with probability 2^(−k). The infinite product is positive if the displayed sum is finite. For necessity, at each essential interval [i,i+k−1] use only the subevent of failure in which the preceding mark i−1 is one. Except possibly the first boundary event its probability is 2^(−k−1). For two intervals in the essential list, if their extended supports touch or overlap, the later predecessor lies in the earlier all-zero interval, so the events are disjoint. Otherwise the events are independent. Thus for the number of such failures the variance is at most its mean. A diverging sum gives probability zero of no failures by Chebyshev on growing finite batches. This is an exact probability statement for independent free marks, not a stochastic assumption about consecutive primes.

## Archive draw and replay

[Parmenides's height-halving wall restart](https://github.com/eliottcassidy2000/abstract-structures/commit/5cd87861464370f9d88519b4db653223de8ce186) locates the odd base; [the constant-one hidden cube](https://github.com/eliottcassidy2000/abstract-structures/commit/7f47778846a976798b30e2edf4df167e66821221) shows why a wall cannot supply the missing integer marks; [the marked K₄](https://github.com/eliottcassidy2000/abstract-structures/blob/ac0a2cdfb616e31c7989ec2b631e2ab70a6e9c7f/abstract-concepts/gilbreath-marked-k4-contact-reset.md) supplies the labelled XOR; the [disjoint staircase seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/disjoint-staircase-four-color-seams.md) retains the actual interval addresses. The new step is replacing every cap-three odd-base test by one middle-mark hit per indispensable interval and characterizing the surviving infinite measure. None of these statements provides a cap or the required marks for actual prime gaps.

The replay checks both the full and record-reduced interval tests against all 349,524 words through length nine:

```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function getwall(a){const w=[];while(a.length){w.push(a[0]);a=D(a);}return w;}
function clauses(w){let j=w.indexOf(1), rows=[], essential=[];if(j<0)return {j,rows,essential};
 let high=j;
 for(let k=j+1;k<w.length;){if(w[k]===1){k++;continue;}let b=k;while(b<w.length&&!w[b])b++;const L=b-k;
 for(let i=1;i<=L;i++)rows.push([i,i+k-1]);
 for(let i=high+1;i<=L;i++)essential.push([i,i+k-1]);high=Math.max(high,L);k=b;}
 return {j,rows,essential};}
function predict(a,w,red){const {j,rows,essential}=clauses(w);if(j<0)return a.every(x=>x===0);
 if(a.some((x,i)=>i<j&&x!==0)||a[j]!==1)return false;
 return (red?essential:rows).every(([l,r])=>a.slice(l,r+1).some(x=>x===1||x===2));}
let tested=0;
for(let n=1;n<=9;n++)for(let v=0;v<4**n;v++){
 const a=Array.from({length:n},(_,i)=>(v>>(2*i))&3), w=getwall(a), p=w.map(x=>x&1), y=w.every(x=>x<=1);
 if(predict(a,p,false)!==y||predict(a,p,true)!==y)throw Error([a,w]);
 tested++;
}
console.log({tested});
```
