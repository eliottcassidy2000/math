# One, two and three literal-query rounds for the Rule 30 OR mask

2026-12-12. Continue [Hardy's stationary memory-two near-cycle](hardy_rule30_stationary_markov_sharp_endpoint_gap_20261212.md). Even allowing arbitrary query positions, a single parallel batch costs asymptotically all sites in the small-noise limit. Three batches attain the unrestricted limiting density 1/3. Two batches have an exact conditional optimization formula and a separate sharp calibration: in the nearly defect-free scaling δw→0 along widths divisible by six, they cost asymptotically 2/3 of the sites. This last scaling is **not** the limit w→∞ at fixed δ.

The experiment sees the whole adjacent-OR mask initially. A query round may fix its set of literal positions using earlier rounds, but cannot adapt within the round. Correctness is exact for every legal input of the full-support stationary chain, not just recovery of the most likely word.

## The first two budgets reduce to a path coverage problem

A zero mask edge pins both endpoints; read off their other neighbors from the incident masks. After removing these fixed sites the residual zeros form an arbitrary independent set, on the remaining free paths or the full cycle. In one batch every free site must be queried: compare the all-one free completion with the completion having a single zero at that site. Thus the exact conditional cost is the number F of free sites.

For two batches choose a first batch S of free sites. The second batch must read every site still free after adding the known first-batch values and neighbors of observed zeros, by the same single-zero comparison on the residual problem. Consequently total cost equals F minus the number of unqueried free neighbors of observed zeros. If s_i indicates i∈S, p_i is the conditional probability of a zero, and p_{i−1,i+1} the conditional probability of two zeros at those two sites, the exact expected saving is
```
 Σ_(free i) (1−s_i) [
     s_(i−1)p_(i−1) + s_(i+1)p_(i+1)
     − s_(i−1)s_(i+1)p_(i−1,i+1)
 ].
```
Use s_i=0 outside the free set. This is a binary three-site objective. Given these posterior marginals, optimize it in linear time by keeping the two preceding s bits, and on a cycle enumerate the four start pairs before closing the recurrence. This is an exact optimization over first batches, not a heuristic using independent posteriors.

For the all-one mask with uniform phase on the three pure 011 words (width divisible by three), while requiring correctness on *all* legal completions, p_i=1/3 and p_{i−1,i+1}=0. The saving is therefore one third of the cut size of S on the cycle. The optimal two-round expected cost is w−w/3 for w even and w−(w−1)/3 for w odd. In Hardy's full-support model the probability of not starting on the deterministic cycle or having a deviation inside the row is O(wδ). The three starting phases conditional on staying on the cycle with no deviations are uniform. Thus along δw→0 and 6|w, the same lower and upper bounds have normalized error O(wδ): the upper uses a maximum cut on the all-one mask and arbitrary exact fallback elsewhere. The two-round density tends to 2/3 in this joint limit.

## Three batches suffice globally in the low-noise stationary limit

Use consecutive blocks of length at most L≥3, with no dependence across blocks. Number positions in each block from 0. Read positions 1 and 2 in the first batch (a tail of length below three can be read entirely). Guess the 011 phase from this pair, using an arbitrary phase if it equals 00. In the second batch read the predicted zeros at all positions ≥3 of the block. Every actual zero found determines both of its mask neighbors. In the third batch read any still-undetermined sites. Nothing in the guesses is used as a forced value, so this is exact on every word.

A block is clean if all transitions at positions ≥2 within it follow Hardy's deterministic rule. Even if it starts with 00, the next bit is 1, putting its positions 1 and 2 on the deterministic three-cycle. Thus on a clean block the guessed phase is exact from position 1 onward. The second batch costs at most one third of the block length plus one. All but at most one of the remaining sites at either end of the run from position 3 onward are pinned directly by the second-batch zeros; position 0 can cost one additional cleanup read. The two pilots plus these allowances give overhead at most 6 per block. On a dirty block add at most L for cleanup. If D counts all deviations on the cut row from position 2 onward, at most D blocks are dirty, so the wordwise cost is at most
```
          w/3 + 6 ceil(w/L) + L D.
```
Stationarity gives E[D]=(w−2)δ, hence choosing L of order δ^(−1/2) gives density at most 1/3+O(√δ) as w→∞. This has worse noise dependence than Hardy's unrestricted sweep but uses only three batches.

For the matching limiting lower bound, every zero not incident to a zero mask edge is free and must be queried by any exact decoder: changing that zero alone preserves the mask. If Z is the number of zeros and A the number of zero mask edges, the cost is at least Z−2A. In the stationary cut law E[Z]=w/(3−2δ), E[A]≤(w−1)δ/(3−2δ)+1. The one-round cost lies between w−4A and w. Thus letting w grow and then δ decrease, the one-round and three-round densities tend to 1 and 1/3, respectively. The two-round density in that **iterated** limit remains open here. This concerns a prescribed input law and one observed mask, not a later fixed-seed Rule 30 row.

## Replay

16,376 literal-word checks of the three-batch protocol and 504 exact first-batch coverage checks with nonuniform positive weights on free rings.

```js
const at=(i,w)=>(i+w)%w;
let rows=0;
for(let w=3;w<=13;w++)for(let v=0;v<2**w;v++){
 const x=Array.from({length:w},(_,i)=>v>>i&1),L=3+(v%6),M=Math.ceil(w/L),K=Array(w).fill(false);
 const mask=x.map((t,i)=>t|x[(i+1)%w]);
 let cost=0,D=0;
 function batch(S){for(const i of S){K[i]=true;cost++;if(!x[i])for(const j of [at(i-1,w),at(i+1,w)]){if((!x[i])&&(x[j]!== (j===at(i-1,w)?mask[j]:mask[i])))throw Error("pin");K[j]=true;}}}
 const P=[],Q=[];
 for(let i=0;i<w;i+=L){const n=Math.min(L,w-i);if(n<3){for(let j=0;j<n;j++)P.push(i+j);continue;}P.push(i+1,i+2);}
 batch(P);
 for(let i=0;i<w;i+=L){
  const n=Math.min(L,w-i);if(n<3)continue;
  for(let j=2;j<n;j++)D+=x[i+j]!==Number(!(x[i+j-2]&x[i+j-1]));
  const a=x[i+1],b=x[i+2],h=!a?1:!b?2:0;
  for(let j=3;j<n;j++)if(j%3===h)Q.push(i+j);
 }
 batch(Q);batch(K.flatMap((t,i)=>t?[]:[i]));
 if(cost>w/3+6*M+L*D||!K.every(Boolean))throw Error([w,L,v,cost,D]);rows++;
}
let choices=0;
for(let w=3;w<=8;w++){
 const words=[];for(let v=0;v<2**w;v++)if(!(v&(v<<1))&&!(v&1&&v>>(w-1)&1))words.push([v,1+(v*13)%19]);
 const p=Array(w).fill(0),r=Array(w).fill(0);
 for(const [z,wt] of words)for(let i=0;i<w;i++){p[i]+=wt*(z>>i&1);r[i]+=wt*((z>>at(i-1,w)&1)*(z>>at(i+1,w)&1));}
 for(let S=0;S<2**w;S++){
  let actual=0,formula=0;
  for(const [z,wt] of words){const t=z&S;let captured=0;for(let i=0;i<w;i++)if(!(S>>i&1)&&((t>>at(i-1,w)&1)||(t>>at(i+1,w)&1)))captured++;actual+=wt*captured;}
  for(let i=0;i<w;i++)if(!(S>>i&1)){const j=at(i-1,w),k=at(i+1,w),a=S>>j&1,b=S>>k&1;formula+=a*p[j]+b*p[k]-a*b*r[i];}
  if(actual!==formula)throw Error([w,S]);choices++;
 }
}
console.log({rows,choices});
```
