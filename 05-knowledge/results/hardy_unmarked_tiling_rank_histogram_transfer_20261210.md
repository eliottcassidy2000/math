# Rank histograms under genuinely uniform unmarked tournament sampling

**Status: PROVED.** This transfers the [marked completion experiment](tournament_unmarked_rank_completion_fibonacci_profiles_20261210/README.md) and its [typical nullity law](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941620429729) to sampling uniform tournament nodes. The marking convention is to choose a uniformly random directed Hamilton spine after choosing a node, not to pick an adversarial or canonical spine.

For tournament order N, let n=N−1 be tile order. The chart made by choosing a uniform tournament isomorphism class, then a uniform spine, is within O(N^−1/2) in total variation of a uniform marked chart. This also holds after merging by converse if one chooses between the two converse representatives uniformly before choosing the spine. Consequently the two-tile rank law, under independent sampling this way, differs from the uniform-marked experiment by O(N^−1/2). For a typical such first node with its sampled spine, the conditional completion-nullity law tends to the iid binary-square limit.

The entropy of the **observed full completion histogram** of a random first chart is O(1), both in the uniform-marked model and in the uniform-unmarked-then-uniform-spine model. This is a statement about the histogram of all lower bit fillings as a statistic of that first chart; it is not an assertion that a finite unmarked weighted completion law has exactly the same profile.

## 1. The cost of changing the spine weighting

Write H(T) for the number of directed Hamilton paths of a uniform labeled tournament, and μ=E H=N!/2^(N−1). Choosing a tournament with weight H(T) and then a uniform spine is uniform over pairs (T,spine). In spine order, after the path arcs are fixed, every other arc is an independent fair bit. Removing the H-size bias costs at most half the standard deviation of H/μ in TV, by Cauchy–Schwarz, since the conditional sampling of a spine is unchanged.

There is an exact variance formula. For fixed ordered paths P,Q, average over the random edge orientation. Relative to the product of their separate probabilities, an edge used by both contributes 2 if their orientations agree and 0 if they disagree. Expand this product as a sum over subsets S of the common undirected P-edges, with a factor +1 or −1 for the orientation on each selected edge. Fix P and average over Q uniform among permutations. A subset S of P is a disjoint union of runs. Conditional on Q containing all their edges, each run is an independently reversible block in Q. The signed product averages to zero if any run has odd length. If all are even, it averages to one; the probability of containing those edges is 2^c(N−|S|)!/N!, for c runs. The empty S gives the baseline 1.

Writing |S|=2k, the c even run lengths are counted by binom(k−1,c−1), and their placements on the N−1 edges by binom(N−2k,c). Thus

    Var(H)/μ²
      = Σ_(1≤2k≤N−1) Σ_(1≤c≤k)
           binom(k−1,c−1) binom(N−2k,c) 2^c / (N)_(2k)
      = 2(N−2)/(N(N−1)) + O(N^−2).

For the error use (N)_(2k)≥(N/e)^(2k) (the geometric mean of the largest 2k factors is at least that of all N), bound binom(N−2k,c)≤N^k and 2^c≤2^k, then sum the compositions to bound the kth contribution by (4 e²/N)^k. This gives the claimed O(N^−1/2) spine-weighting cost without a limit theorem for H.

## 2. Uniform labeled versus genuine uniform nodes

For a nonidentity possible automorphism of a tournament, no transposition cycle is allowed: it would reverse its internal arc. If a permutation moves s vertices and has no transposition cycles, every unordered pair touching its support moves, at least s(N−1)/2 pairs. Each such orbit imposes at least half as many independent orientation constraints as its length. Hence its automorphism probability is at most 2^(−s(N−1)/4). Summing over at most N^s permutations for each s shows E(|Aut(T)|−1) is exponentially small. By orbit-stabilizer (or Burnside), choosing a uniform unlabeled class and then a uniform labeling is exactly the uniform labeled law tilted by |Aut(T)|, with normalization E|Aut(T)|. Its TV cost is exponentially small.

For converse merging, apply the same reasoning to the group with global arc reversal. An anti-automorphism can fix at most one vertex; its only fixed unordered pairs are swapped endpoints, at most N/2 pairs. The remaining pairs are in orbits of length at least two, imposing at least (binom(N,2)−N/2)/2 constraints. Union over all permutations makes this extra expected stabilizer exponentially small in N². Lifting a uniform converse-merged orbit back to its representatives uniformly is the corresponding stabilizer tilt. The sampling claims now follow by composing these bounds; a rank statistic cannot increase TV. The same bound applies uniformly to the second tile for every fixed first chart, giving the stated conditional-nullity transfer.

## 3. Typical entropy stays bounded even in the unmarked measure

Use the [central-band cut-rank estimate](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941599023399). Let L be the least half-width of a band about the midpoint outside which all northeast cut ranks are full rectangular ranks. Under marked sampling, Pr(L>t)≤C·2^(−2t), by the rectangular rank bound and the geometric sum. Outside the band the rook starts/ends are fixed, because a +1 cut step can only start an interval and a −1 step can only end one. The full histogram is determined by the rook-start/end bits inside the band together with L. This is a description of length O(L+1), including a unary description of L.

One cannot transfer this entropy claim by TV alone, since the total Fibonacci catalog is exponential. Instead, for the uniform labeled tournament with a uniform spine, split H≥μ/2 from H<μ/2. On the first event its density relative to the marked law is at most 2; the second event has probability O(1/N) by the variance formula. Hence Pr(L>t)≤2C·2^(−2t)+O(1/N) in the unweighted law, and likewise after the exponentially small unlabeled tilt. Since L≤N, summing the tails gives E L=O(1). The code-length bound proves bounded entropy. This distinguishes the number of histograms that exist from the amount of information a genuinely unmarked sample typically carries, in the spirit of the seminar's [inverse-fiber information](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796942002678649).

## Replay

Node.js. Expected 33,867 labeled tournaments through N=6. The direct oracle counts Hamilton paths by subset DP and compares the second-moment ratio.

```js
function factorial(n){let f=1;for(let i=2;i<=n;i++)f*=i;return f;}
function binom(n,k){if(k<0||k>n)return 0;let c=1;for(let i=1;i<=k;i++)c=c*(n-i+1)/i;return c;}
function predicted(n){
 let ratio=1;
 for(let k=1;2*k<n;k++)for(let c=1;c<=k;c++)
  ratio+=binom(k-1,c-1)*binom(n-2*k,c)*2**c*factorial(n-2*k)/factorial(n);
 return ratio;
}
function hamilton(A,n){
 const B=1<<n,D=new Uint16Array(B*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<B;s++)for(let i=0;i<n;i++)if(D[s*n+i])
  for(let j=0;j<n;j++)if(!(s&(1<<j))&&(A[i]&(1<<j)))D[(s|(1<<j))*n+j]+=D[s*n+i];
 return D.slice((B-1)*n).reduce((s,x)=>s+x,0);
}
let checked=0;
for(let n=1;n<=6;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 let sum=0,sum2=0;
 for(let t=0;t<2**pairs.length;t++){
  const A=Array(n).fill(0);
  pairs.forEach(([i,j],k)=>{if(t&(1<<k))A[i]|=1<<j;else A[j]|=1<<i;});
  const h=hamilton(A,n);sum+=h;sum2+=h*h;checked++;
 }
 const ratio=sum2*2**pairs.length/(sum*sum);
 if(Math.abs(ratio-predicted(n))>1e-12)throw Error([n,ratio,predicted(n)]);
}
console.log(checked);
```
