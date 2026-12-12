# Sparse Rule 30 inverse noise has a compound Poisson law

Archive draw: the [Rule 30 de Bruijn reset](https://github.com/eliottcassidy2000/math/blob/27fd225e25a48250a809991756669acec9cc3e76/01-canon/theorems/THM-4204-rule30-debruijn-reset-and-dyadic-prefix-saturation.md) supplies literal boundary guards. The [ternary characteristic-return archive](https://github.com/eliottcassidy2000/math/blob/a7bf55f30028c42bd4df2179eb3fc1c6e4da8eb4/05-knowledge/results/fermat_rule30_trit_characteristic_entropy_orders_twelve_fifteen_20261211.md) is a contrast: its pruned graph counts coherent recurrent words, whereas here the finite-state device localizes a disturbance. [Euclid](https://github.com/eliottcassidy2000/math/commit/30a87d42516aa01f7d31662e64231f0e80cc5591) computed the single-flip law and fixed-rate mean; [Lagrange](https://github.com/eliottcassidy2000/math/commit/5670c7ed6c970e944183b8ed2f70483330b45d82) computed two-flip interference. Here the new target is the entire noisy count in a growing observation window.

## Theorem

Take a two-sided fair iid binary target and independently flip each target bit with probability e. Invert both tapes by the spatial Rule 30 inverse. Let D_N count source disagreements at sites 0 through N-1. Let Z be the number of source disagreements on the whole line from one target flip in a fresh fair tape. Then, with an absolute constant C,

    d_TV(Law(D_N), CPois(Ne, Law(Z))) <= C(e + Ne^2).

The mark generating function is Euclid's H(z)=z/(4-2z-z^2). In particular, for e=lambda/N the limiting generating function is exp(lambda(H(z)-1)) and the total variation error is O((lambda+lambda^2)/N). For general Ne -> lambda the bound to the limiting law adds at most |Ne-lambda|. The limiting mean and variance are 5 lambda and 47 lambda. Clumping is real: an ordinary Poisson approximation with mean 5 lambda gives the wrong no-damage probability. The limiting no-damage probability is exp(-lambda).

## Guard coupling

State labels 0,1,2,3 describe the source pair. Reading target y_j moves from the pair at j to the pair at j-1 by g_0=(0,2,3,3) or g_1=(2,0,1,1). In increasing target order the word 0010 has composition g_0 g_0 g_1 g_0, constant with value 3. Thus a common reset to the right fixes the initial pair for an isolated perturbation; a common reset to the left stops its influence.

First suppress noise outside target indices 1 through N. Removing noise at indices <=0 cannot affect the observed source sites. To handle noise at indices >N, start at N+1 and look for the first chunk equal to 0010 in the consecutive, disjoint chunks of four on the unperturbed tape. The mean number of bits through the end of that chunk is 64. With probability at least 1-64e, none of those bits is flipped, so the two noisy tapes (full and outside-suppressed) have the same recovered source pairs at the right boundary of the observation. They agree throughout the observation because they have identical target bits there.

Condition now on the set I of flips in 1,...,N. For each i in I give it the centered window of radius

    r_i = min(i-1, N-i, min_{j in I, j != i} floor((|i-j|-1)/2)),

with empty minimum infinite. The windows are disjoint. Make an auxiliary fair tape for each i by copying the true target in its window and filling everything else with fresh independent bits, independently for each auxiliary tape. Conditional on I these tapes are iid, each a full fair tape. Their single-flip marks therefore have law Z independently, even if the windows are of different lengths.

If the unperturbed bits on each side of i in its window contain a reset, the auxiliary mark uses only that window. The original/noisy pair has the same right reset, and the left reset restores coincidence regardless of what happened at larger indices. In particular the actual discrepancies in that window are exactly the isolated ones. There is no discrepancy in the gaps: starting from the common right boundary, both deterministic inverse trajectories agree until a flipped bit, and have coalesced by the left guard. Consequently the modulus of the difference of distributions is bounded by the probability that at least one window lacks either guard, plus the 64e boundary error.

For radius r the conditional probability of missing either guard is at most 2(15/16)^floor(r/4) <= C0 rho^r, where rho=(15/16)^(1/4)<1. Since rho^min is the maximum of the individual costs, it is bounded by their sum. The two boundary sums have expected total <= 2e/(1-rho). For the neighbor terms use all ordered pairs of flips and sum over distances d>=1, at most 2Ne^2 sum_d rho^floor((d-1)/2). Both geometric sums converge. This proves the O(e+Ne^2) bound to the sum of independently marked Bernoulli flips. Finally replace each of the N independent Bernoulli(e) counts by Poisson(e) with the same independent marks, at total variation cost at most Ne^2. No logarithmic window loss is needed: a fixed logarithmic guard would charge all flip pairs equally, whereas the coupling charges only an exponentially decaying interaction in their separation.

The same coupling says more than convergence of the total: assign each cluster's marks to the index of the flipped target. Counts in any fixed finite partition into macroscopic intervals then converge jointly to independent compound Poisson variables of the corresponding intensities. To see this directly, split the observation into those intervals and impose an additional unflipped reset to the right of each boundary as above. For a fixed number of intervals this costs O(e). Inside them use disjoint forced windows, truncated by their own interval boundaries. The actual finite windows recover all the cluster weights, not their microscopic shape.

## Literal guard control

The following checks the empty-memory identity and every central flip with four intervening bits on each side, padded by the indicated guard. It tests all four incoming boundary states; the proof does not rely on this finite check.

```js
const g=[[0,2,3,3],[2,0,1,1]], reset=[0,0,1,0];
const map=(w,s)=>w.reduceRight((a,b)=>g[b][a],s);
if (![0,1,2,3].every(s=>map(reset,s)===3)) throw Error("reset");
let checked=0;
for(let mask=0;mask<256;mask++) for(let b=0;b<2;b++){
  const mid=Array.from({length:8},(_,i)=>mask>>i&1);
  const w=[...reset,...mid.slice(0,4),b,...mid.slice(4),...reset];
  let observed;
  for(let s=0;s<4;s++){
    let a=s,c=s,m=0;
    for(let i=w.length-1;i>=0;i--){
      a=g[w[i]][a]; c=g[w[i]^(i===8?1:0)][c];
      if((a^c)&2) m|=1<<i;
    }
    if((observed!==undefined && observed!==m) || m>>9 || !(m>>8) || a!==c)
      throw Error("guard");
    observed=m; checked++;
  }
}
console.log(checked); // 2048
```

Scope: spatial Haar inverse and independent target noise only; no inference about the isolated seed's center, finite Collatz orbits, or every polynomial-time cellular automaton inverse.
