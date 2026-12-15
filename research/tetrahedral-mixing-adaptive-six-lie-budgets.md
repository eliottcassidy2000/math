# Exact finite adaptive noisy budgets for the tetrahedral mixing graph

The [mixing cycle-space problem](https://github.com/eliottcassidy2000/math/blob/7f1f70f3ca41a322beb3e0e4de77379ef14eff0c/research/bott-mixing-graph-noisy-fixed-probes-cycle-distance.md) has eight possible graphs on K4 once the boundary is given. A known affine translate changes query answers by known bits, so it suffices to take zero boundary. In the model allowing adaptive repeated edge queries and up to e wrong answers, exact worst-case budgets for e=0,…,6 are **3,6,9,12,15,18,21**. This is an exhaustive finite result, not an all-e conjecture stated as a theorem.

A state keeps the remaining lie budget for each of the eight candidates (−1 means excluded). To try an edge, subtract one from the budget of every candidate inconsistent with the answer, and recursively check both answers. Thus a state is solvable in at most t reads iff it has at most one candidate or some edge sends both possible answers to solvable states with t−1 reads. This recurrence is necessary as well as sufficient, including repeats; it does not approximate the hidden graph by a scalar score.

For a safe prune, a candidate at remaining budget b admits exactly Σ_{j=0}^{min(b,t)} binom(t,j) answer strings along any depth-t binary strategy (pad earlier leaves). Fixing the candidate, each choice of lie positions specifies a unique transcript, and distinct choices give distinct strings. Distinct candidates of a valid decision tree need disjoint transcripts. Consequently any state with summed volume exceeding 2^t is impossible. This also solves the first odd case of the [one-error bracket](https://github.com/eliottcassidy2000/math/blob/513a8afba8de2c57606ed194ee5a6d3dd7df9927/research/bott-complete-mixing-graph-adaptive-one-error-exact-even.md): on K5 the six-dimensional cycle space has 64 candidates, requiring at least 64·10>2^9 transcripts with one possible error in nine reads. The matching upper scheme takes ten, which is therefore exact.

```js
const edges=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)edges.push([i,j]);
const C=[];
for(let w=0;w<64;w++){
  let b=0;
  for(let j=0;j<6;j++)if((w>>j)&1)b^=(1<<edges[j][0])|(1<<edges[j][1]);
  if(!b)C.push(w);
}
const reads=edges.map((_,j)=>C.map(w=>(w>>j)&1));
const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x};
for(let e=0;e<=6;e++){
  const memo=new Map;
  function f(v,t){
    if(v.filter(z=>z>=0).length<=1)return true;
    if(!t)return false;
    let volume=0;
    for(const z of v)for(let j=0;j<=Math.min(z,t);j++)volume+=choose(t,j);
    if(volume>2**t)return false;
    const key=v.join(",")+","+t;
    if(memo.has(key))return memo.get(key);
    for(const row of reads){
      if(f(v.map((z,i)=>Math.max(-1,z-row[i])),t-1) &&
         f(v.map((z,i)=>Math.max(-1,z+row[i]-1)),t-1)){
        memo.set(key,true);return true;
      }
    }
    memo.set(key,false);return false;
  }
  if(f(Array(8).fill(e),3*e+2)||!f(Array(8).fill(e),3*e+3))throw e;
}
```

Establishing or refuting 3e+3 for arbitrary e, or closing the odd-order one-error bracket beyond K5, requires another argument.
