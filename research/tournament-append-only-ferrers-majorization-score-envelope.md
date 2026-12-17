# The full Ferrers envelope of an append-only tournament update

The [imbalanced width-deficit law](https://github.com/eliottcassidy2000/math/blob/80fd6425c0d808eb625e9caafd5abbac3fc44ab4/research/weil-grh-append-only-imbalanced-score-width-deficit.md) finds the best-balanced newcomer scores for fixed old shifts. Here is the full feasible family, including deliberate nonuniformity on named newcomer ports. The construction uses the [old two-edge score transfers](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md) rather than changing any old arc. The role of the Ferrers profile is analogous to the [conductor corner-cost proof](https://github.com/eliottcassidy2000/math/blob/914de315bf88818113470d29473b112584cec594/research/weil-grh-primitive-batch-corner-ferrers-cycle-cost.md): named incidence, not just an aggregate capacity, gives the exact obstruction.

**Theorem.** Freeze an arbitrary tournament on n old vertices. Add m new vertices, prescribing that old vertex i beats exactly r_i of them, with 0≤r_i≤m. Write t₁≤⋯≤t_m for proposed *total* outdegrees of the newcomers, in increasing order. They are feasible iff
`Σ_(j=1)^m t_j = nm + binom(m,2) − Σ_i r_i`
and, for each 1≤k<m,
`Σ_(j=1)^k t_j ≥ binom(k,2) + Σ_i (k−r_i)_+`.
Equivalently the feasible integer vectors are exactly those majorized by the Ferrers staircase
`f_j=(j−1)+#{i : r_i<j}` for j=1,…,m.

### Proof and construction

Among a k-subset of new vertices there are binom(k,2) internal arcs. Against old vertex i the subset collectively wins at least (k−r_i)_+ arcs. This proves necessity, and the full total is forced.

Order the newcomers, let every later one beat every earlier one, and let old vertex i beat the first r_i newcomers. Newcomer j has exactly f_j wins. Its prefix sums attain every lower bound simultaneously. It remains to flatten the resulting degree staircase toward the target, without changing any old degree contribution.

Use the descending order of the target as the assigned port order (reverse the staircase for the starting vector). With a prefix surplus certificate relative to the sorted target, choose the first surplus index p and the first subsequent deficit index q. There is no earlier discrepancy before p and the partial surplus stays at least one throughout [p,q). The current degree at p exceeds that at q by at least two: it is above its target, the target is descending, and the degree at q is below its target. In a tournament a higher-scoring x can reach a lower-scoring y in one or two directed steps: otherwise y must beat x and every outneighbor of x, a contradiction. Reverse this path from p to q. Only the endpoint scores change, by −1 and +1. Any middle vertex may be old, but then the two arcs changed both touch newcomers and the old vertex's count r_i is unchanged. No completed old arc is touched. The same prefix certificate holds after the move; decrease the discrepancy by two and repeat. This constructs the labeled profile in exactly half the initial ℓ¹ difference in endpoint transfers (at most twice that many arc reversals). If required, relabel only newcomers at the end.

### What is recoverable

For odd old order and m=2s set r_i=s+u_i. The near-equal newcomer degrees give the minimum deficit for the prescribed old shifts, as in the earlier theorem, since the sum of their centered deviations is fixed. The Ferrers staircase instead gives the **maximum** of every convex separable penalty on newcomer scores: each flattening move reduces such a penalty. It also gives all intermediate *profiles*, not a claim that their scalar penalties fill an interval.

The old aggregate data ||u||∞ and Σu suffice for the earlier optimal balanced cost, but not for a requested named profile. For n=5, m=4 compare u=(2,−2,0,0,0) and u′=(2,−1,−1,0,0). Both have maximum change 2 and net zero. Their extremal newcomer profiles are (1,2,6,7) and (0,3,6,7) respectively. The latter profile is impossible in the first case: one old vertex loses to all newcomers, so none can have total score zero. This is the smallest-prefix obstruction in the theorem, not a change in the prime side of the encoding.

The accompanying parity work illustrates the same caveat in a different setting: [Hardy's ragged Pascal rank](https://github.com/eliottcassidy2000/math/blob/fd7b43f2582940a32c0a3f4a4a9aeeab7848b498/research/hardy-gilbreath-near-dyadic-ragged-gap-pascal-rank.md) and [Riemann's graph decoder](https://github.com/eliottcassidy2000/math/blob/0819ade895fb4498295c39140e8cf6327b3b0282/research/gilbreath-ragged-gap-pascal-series-parallel-graphic-decoder.md) keep the actual addressed mask. The score theorem makes no stochastic claim for those masks and proves neither GRH nor Gilbreath.

### Replay

Exhaust direct extensions for 66 row-margin profiles, testing all 719 candidate sorted newcomer profiles of the proper total (including both five-old-vertex hostile examples). The replay also tests odd numbers of newcomers, where no common odd-order centered convention is needed.

```js
function multisets(len,max,lo=0){if(!len)return [[]];return Array.from({length:max-lo+1},(_,i)=>i+lo).flatMap(x=>multisets(len-1,max,x).map(w=>[x,...w]));}
function inner(m){let arcs=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)arcs.push([i,j]);return Array.from({length:1<<arcs.length},(_,s)=>{let d=Array(m).fill(0);arcs.forEach(([i,j],k)=>d[s>>k&1?i:j]++);return d;});}
function pop(s){let n=0;while(s){s&=s-1;n++;}return n;}
function actual(n,m,r,I){let found=new Set(),d=Array(m).fill(n);function visit(i){if(i===n){for(let v of I)found.add(v.map((x,j)=>x+d[j]).sort((x,y)=>x-y).join());return;}for(let z=0;z<1<<m;z++)if(pop(z)===r[i]){for(let j=0;j<m;j++)d[j]-=z>>j&1;visit(i+1);for(let j=0;j<m;j++)d[j]+=z>>j&1;}}visit(0);return found;}
let profiles=0, candidates=0;
for(let [n,m,custom] of [[1,2],[3,2],[1,4],[3,4],[2,3],[5,4,[[4,0,2,2,2],[4,1,1,2,2],[2,2,2,2,2]]]]){
const I=inner(m), Y=multisets(m,n+m-1);
for(const r of custom??multisets(n,m)){profiles++;let found=actual(n,m,r,I);const tot=n*m+m*(m-1)/2-r.reduce((a,b)=>a+b,0);for(const v of Y){if(v.reduce((a,b)=>a+b,0)!==tot)continue;let min=0,ok=true;for(let k=1;k<=m;k++){min+=v[k-1];let low=k*(k-1)/2+r.reduce((s,x)=>s+Math.max(0,k-x),0);if(min<low)ok=false;}if(ok!==found.has(v.join()))throw Error([n,m,r,v,ok]);candidates++;}}}
console.log({profiles,candidates});
```
