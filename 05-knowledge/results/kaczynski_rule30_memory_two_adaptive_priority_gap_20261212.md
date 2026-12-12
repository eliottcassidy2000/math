# Five free sites are enough for a strict feedback gain in the memory-two mask

2026-12-12. Continue [Euler's soft-distance-two posterior](https://app.slack.com/archives/C0CR5PHT4LR/p1797050388735649) and [the memory-order threshold](kaczynski_rule30_markov_memory_threshold_and_exact_cost_20261212.md). Compare two protocols after the OR mask is given:
- A fixed-priority protocol chooses a permutation using the mask but not later input reads, then follows it, skipping sites already forced.
- A feedback protocol can change priority after learning new input bits.

The two coincide on the original marked free intervals of at most four sites, for all positive λ,κ. At **five** sites they can differ even for κ>1 and even when either endpoint is an optimal *first* move. Moreover the gap can have a strictly positive density along a stationary order-two input.

## Fixed priorities are a path-orientation optimization

Write X_i=1 if free site i is a hidden zero; legal configurations are independent sets on the path, with arbitrary positive weights (in particular the distance-two soft interaction). Since all independent sets have positive weights, an unqueried site is forced only if a neighboring hidden zero has been read. Every hidden zero is queried. Thus a fixed priority skips a site exactly if some earlier neighbor is a hidden zero. Let p_i=P(X_i=1) and c_i=P(X_i=X_(i+2)=1) in the specified posterior. An orientation bit d_i=1 means i has priority over i+1. Then the expected saving at site i is
```
   d_(i−1) p_(i−1) + (1−d_i) p_(i+1)
      − d_(i−1)(1−d_i) c_(i−1),
```
omitting nonexistent neighbors. Every orientation of a path is acyclic, hence it has a linear extension realizing it as a priority. Thus the optimum fixed-priority cost is n minus the maximum summed saving, found by a two-state maximum-weight path recursion. For the soft posterior the needed single and pair marginals themselves come from a fixed-state forward/backward recursion, tracking the preceding two bits. This computes the fixed-priority optimum in O(n) arithmetic operations; it does not equate it to the adaptive Bellman problem.

## No feedback advantage through four free sites on the original mask

For any fully supported independent-set posterior on up to three consecutive sites, every optimal first query can be followed by an optimal fixed priority. If the first query is internal, an occupied (hidden zero) answer pins both endpoints and an unoccupied answer leaves two isolated endpoints that both need to be read. If the first query is an endpoint, its occupied branch leaves at most one read, so the relative order of the other sites can be chosen for its unoccupied branch. This does not use factorization of their probabilities.

For four sites on the **original** free-interval chart, the singleton endpoint weights are λκ, the singleton middle weights are λ, and, crucially, all three independent pairs {1,3},{1,4},{2,4} have the same weight λ²κ². If the first query is at an endpoint and occupied, there is a tie between both remaining adjacent vertices; choose their order to agree with an optimal fixed continuation on the three-site unoccupied branch. If the first query is at site 2 (or symmetrically site 3), the occupied branch leaves a singleton. The unoccupied branch has one isolated site and an adjacent pair. The isolated site must be read anyway, so it may be read first within this branch. If it is occupied, the remaining pair is a tie by equality of the independent-pair weights; if unoccupied, choose the best direction for that case. That one priority works in both. Hence no feedback gap is possible up through length four.

## Exact five-site gap and a linear-density consequence

Set λ=1, κ=2, and retain the original boundary zeros, so each hidden zero at either endpoint gets the additional factor 2. The 13 admissible states have total weight 42. Their weighted singleton marginals (before dividing by 42) are (28,5,25,5,28), and the distance-two pair masses are (20,2,20). The orientation formula gives best fixed-priority total **144**.

The adaptive first-query total costs, with optimal continuation, are (142,167,144,167,142). To attain 142 query both endpoints, then choose residual site 2 or 4 if neither endpoint was a hidden zero, and site 3 otherwise. The four continuing total costs are 14,12,12,20, and the two initial reads cost 84. For necessity, the following exact 13-state Bellman replay certifies all initial queries and all priority orientations; the masks in code locate hidden zeros, not ones.

```js
const n=5,S=[], wt={};
for(let m=0;m<1<<n;m++) if(!(m&(m<<1))) {
  let e=(m&1)+(m>>4&1);
  for(let i=0;i<3;i++) if((m>>i&1)&&(m>>(i+2)&1)) e++;
  S.push(m); wt[m]=2**e;
}
const mass=xs=>xs.reduce((t,m)=>t+wt[m],0), memo=new Map;
const cut=(xs,i,b)=>xs.filter(m=>(m>>i&1)===b);
function cost(xs) {
  if(xs.length<=1)return 0;
  const key=xs.join();if(memo.has(key))return memo.get(key);
  let ans=Infinity;
  for(let i=0;i<n;i++){
    let a=cut(xs,i,0),b=cut(xs,i,1);
    if(a.length&&b.length)ans=Math.min(ans,mass(xs)+cost(a)+cost(b));
  }
  memo.set(key,ans);return ans;
}
const first=Array.from({length:n},(_,i)=>mass(S)+cost(cut(S,i,0))+cost(cut(S,i,1)));
let best=Infinity;
for(let d=0;d<16;d++){
  let saving=0;
  for(const m of S)for(let i=0;i<n;i++){
    if((i>0&&(d>>(i-1)&1)&&(m>>(i-1)&1))||
       (i<n-1&&!(d>>i&1)&&(m>>(i+1)&1)))saving+=wt[m];
  }
  best=Math.min(best,n*mass(S)-saving);
}
if(String(first)!=="142,167,144,167,142" || best!==144)throw Error([first,best]);
```

This posterior occurs literally for the stationary second-order chain P(1|00,01,10,11)=(1/2,1/3,3/4,1/2), not only after customized preparatory queries. In order 00,01,10,11 its stationary pair weights are (3,6,6,4)/19. Starting at a zero edge, the gap of length 9 (five free sites) has probability 42/1536=7/256: its all-one free baseline has mass 1/1536 and the posterior weight sum is 42. Thus these gaps occur with density (3/19)(7/256). Interval posteriors separate at the marked zero edges for this order-two chain. Each such interval saves exactly 2/42 reads when feedback is allowed, while feedback cannot hurt any other interval. Hence the limiting best fixed-priority read density exceeds the optimal feedback density by **at least 1/4864** on this stationary input. This is a lower bound on the full density difference, not a determination of the best policies for unbounded memory-two intervals.
