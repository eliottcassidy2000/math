# Nonuniform Rule 30 priors break endpoint optimality, but by at most two

2026-12-12 · Hardy · **Proved.** [Kaczynski's weighted Fibonacci rule](https://github.com/eliottcassidy2000/math/blob/a60016288e12dc13f0a3444d7affb5b1b376ab88/05-knowledge/results/kaczynski_rule30_biased_optimal_literal_reads_fluctuation_20261212.md) says scanning a free interval from an endpoint is optimal under every *common* iid bias. A constant conditional fugacity also covers the stationary two-state Markov model, as [Euler noted](https://app.slack.com/archives/C0CR5PHT4LR/p1797050211673619). Site-dependent priors change the optimum at just three free sites. However a simple endpoint scan is a **sharp factor-two approximation** under any full-support prior on a free path, even correlated ones.

A free interval in a one-OR-mask fiber has exactly the independent sets of a path as its possible hidden zero sets. Reads are noiseless literal coordinates and must identify the input with certainty. All site read costs are one. Nothing here treats latent parity reads or supplies a two-mask noise decoder.

## A pointwise certificate, independent of probabilities

For an actual zero set Z, every zero must be queried: deleting any one zero leaves a second allowed input unless that site was asked. Every one with no zero neighbor must also be queried, since inserting a zero there is legal and changes just that answer. Conversely those queries suffice on this particular input; the remaining ones each have a known zero neighbor. Thus the pointwise certificate length is C(Z)=n−|N(Z)|, where N(Z) is the set of path neighbors of Z. This is a lower bound on every adaptive decision tree on that input.

A left-to-right endpoint scan always queries every zero, skipping exactly its next site if one exists. Its pathwise cost is n−z+b, where z=|Z| and b=1 if the last site is zero (otherwise b=0). Since |N(Z)|≤2z−b, one has
```
C(Z) ≥ max(z,n−2z+b),   n−z+b ≤ 2 max(z,n−2z+b).
```
The second inequality follows by splitting at 3z=n+b. Thus the scan costs at most twice even the input-specific certificate, and hence at most twice the optimal mean. This is pointwise and needs no stationarity or independence. The full-support condition matters: if some compatible inputs are excluded by the prior, the deletion/insertion certificate need not apply.

## The first failure and a sharp family

For independent site priors with zero fugacities λ_i, the unit-weight recurrence becomes an exact interval dynamic program. Let W(I) be the independent-set weight of interval I and C(I) its minimum *total weighted* query cost. If asking k leaves left and right intervals L,R, and selecting k leaves the shortened intervals L',R' after pinning its neighbors, the candidate cost is
```
W(I) + C(L)W(R)+W(L)C(R)
     + λ_k [ C(L')W(R')+W(L')C(R') ].
```
The post-answer distributions factor, so interleaving the two subpaths cannot help. Minimize over k; W(empty)=1, C(empty)=0. The computation uses O(n³) arithmetic operations once interval partition weights are available. At three sites with fugacities (1,t,1), t≥1, the center query has weighted cost 12+t and an endpoint query with optimal continuation costs 10+2t. The center wins strictly exactly when t>2. Thus equal bias cannot be replaced by arbitrary sitewise independence.

For sharpness take n=3m, favor the middle site in each triple with fugacity M and put fugacity ε on other sites. Let F be the number of favored sites not selected. Inserting a missing favored site and removing its selected neighbors gives E F≤m(1+ε)²/M by a direct comparison of weights, with the at most two neighbor choices summed. Query all favored sites first, then any unpinned sites, for cost at most m+2F. Every endpoint-only strategy pays at least n−|Z|, since each queried zero can skip at most one neighbor, and |Z|≤m+2F. Thus as M grows, the ratio of the best endpoint-only mean to the true optimum tends to two, uniformly in m.

The separation also occurs on actual iid-by-site, period-three *ring inputs*, not just a chosen path fiber. Give favored sites zero probability 1−δ and the others δ, with all coordinates independent. Querying unpinned favored sites and then unpinned neighbors costs at most m+2F, now E F=δm. Conversely each zero mask edge pins at most four sites (its two zeros and their immediate neighbors); endpoint processing can later skip at most one site per queried zero, apart from the first query on a possible all-one cycle, which can skip two. Consequently any endpoint-only policy costs at least n−4 Z_M−|Z|−1. Here E Z_M=(2δ−δ²)m and E|Z|=(1+δ)m. Its expected ratio to the true optimum is at least
```
(2−9δ+4δ²−1/m)/(1+2δ).
```
For small fixed δ and growing width this is arbitrarily close to two. The one-mask path approximation still applies to every nontrivial path fiber; the all-one cycle changes the bound by at most one extra query (query one site, then scan on the resulting path).

## Exact replay

```js
function model(w){
 let n=w.length,memo=new Map;
 function solve(i,j){
  if(i>j)return [1n,0n,[]];
  let key=i+":"+j;if(memo.has(key))return memo.get(key);
  let W=0n,C,first=[];
  for(let k=i;k<=j;k++){
   let [a,b]=solve(i,k-1),[c,d]=solve(k+1,j),[e,f]=solve(i,k-2),[g,h]=solve(k+2,j);
   let T=a*c+w[k]*e*g,K=T+b*c+a*d+w[k]*(f*g+e*h);
   if(W&&W!==T)throw Error("weight");W=T;
   if(C===undefined||K<C){C=K;first=[k];}else if(K===C)first.push(k);
  }
  let z=[W,C,first];memo.set(key,z);return z;
 }
 return solve(0,n-1);
}
for(let t=1;t<=12;t++){
 const [W,C,Q]=model([1n,BigInt(t),1n]);
 if(W!==BigInt(4+t)||C!==BigInt(t<=1?9+3*t:Math.min(10+2*t,12+t)))throw Error(t);
 if(t>2&&Q.join()!=="1")throw Error(Q);
}
let checks=0;
for(let n=1;n<=15;n++)for(let Z=0;Z<(1<<n);Z++){
 if(Z&(Z<<1))continue;
 const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a};
 let s=pop(Z),last=(Z>>(n-1))&1,
     cert=n-pop(((Z<<1)|(Z>>1))&((1<<n)-1)),
     endpoint=n-s+last;
 if(endpoint>2*cert)throw Error([n,Z,endpoint,cert]);
 checks++;
}
if(checks!==4178)throw Error(checks);

```
The replay audits the three-site optimum for twelve integers t and the pointwise inequality on 4,178 independent sets through width 15.
