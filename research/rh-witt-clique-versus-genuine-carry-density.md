# How many Witt conflict cliques are genuine higher-order carries?

The [rail graph](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md) joins distinct tap indices i,j when i+j≤D and tau_i+tau_j>k, with tau_i=min(k,v_p(i)). A [genuine d-way carry](https://github.com/eliottcassidy2000/math/blob/e808b3a4dd673377be2190d5af772fb232d2550e/research/rh-witt-genuine-three-tap-cutoff-and-higher-order-dilation.md) requires sum i≤D and sum tau_i>(d−1)k. Every genuine d-way carry gives a clique: remove the other d−2 valuations, each at most k, to see the pair condition. But the clique condition is a rapidly worsening surrogate for the joint condition. This complements the [induced-square and width obstruction](https://github.com/eliottcassidy2000/math/blob/6cc721807d02c77fb2f66af6f5a1af4b6d99bd6d/research/rh-witt-first-induced-square-and-clique-deletion-width.md): the deficit persists even for cliques, which have no missing graph edges.

Fix p,k,d with d≥3, and let D tend to infinity. If P is the probability that d independently sampled truncated valuations have every pair sum >k, and N the probability that their total is >(d−1)k, then the exact limiting fraction of d-cliques with a genuine d-way carry is

    (2^(d−1)/d!) N/P.

Here a sampled valuation has mass (1−1/p)p^(−a) for 0≤a<k, and p^(−k) at a=k. The following formulas compute the two probabilities without enumerating the tap indices. Write m=floor(k/2), h=m+1, and w=1−1/p:

    P = p^(−dh) + d w Σ_(a=1)^m p^[−a−(d−1)(k+1−a)],
    N = w^d p^[−(d−1)k] Σ_(s=1)^k p^(−s)
        · [z^(k−s)] (1/(1−z)+1/(p−1))^d.

For example, for triangles at precision 8, P=14/512 and N=13/512; the limiting fraction is 13/21. At precision 27 the same fraction is 74/135. For fixed p,d and then k→∞ this fraction is Θ_(p,d)(k^(d−1) p^[−(d−2)k/2]). Specifically for triangles it is Θ_p(k²p^(−k/2)). These are sequential limits, not a uniform estimate down to the very first interacting degree.

### Counting the geometric and arithmetic losses separately

Valuations are constant in each residue cell modulo p^k. In each such cell of the ordered d-dimensional box, the density of index tuples in a fixed rational polytope is its volume, with O_(p,k,d)(D^(d−1)) boundary error in counts. Equal indices change only the same error term. The simplex for the full index sum has volume 1/d!. For the clique polytope, either all normalized coordinates are at most 1/2, contributing 2^(−d), or exactly one has value u>1/2 and the other d−1 lie in [0,1−u]. The latter volume is d times the integral from 1/2 to 1 of (1−u)^(d−1), again 2^(−d). Thus the ratio of volumes is 2^(d−1)/d!. Ordered and unordered counts have the same ratio.

For P, all valuations can be at least h, which contributes p^(−dh). Otherwise the smallest a≤m must be unique; all others must reach k+1−a and then have pair sums large enough automatically. The smallest cannot be zero. For N set delta_i=k−tau_i; the required sum is at most k−1, and the probability of a deficit vector with total k−s is w^d p^[−(d−1)k−s], with an extra factor 1/w per zero deficit. This gives the coefficient formula. At fixed d the coefficient at n=k−s is binom(n+d−1,d−1)+O_(p,d)((n+1)^(d−2)). Summing the geometric series gives

    N ~ w^d/(p−1) · k^(d−1)/(d−1)! · p^[−(d−1)k].

For d≥3 the sum for P is dominated up to fixed factors by its final term, and P is Θ_(p,d)(p^(−dk/2)). The probability decay therefore comes from loss of a jointly supported valuation, not just from the geometric difference in allowed degrees. It concerns distinct named factors in the finite coefficient model, not repeated edits of one Euler factor, nor the global tensor height or RH.

### Small exact replay

The probability numerators below have common denominator p^(kd); enumerate only valuations, which include the capped top shell.

```javascript
const checks=[
  [2,3,3,14n,13n],[3,3,3,45n,37n],[2,4,3,44n,38n],
  [2,5,3,136n,104n],[2,3,4,24n,19n]
];
for(const [p,k,d,wantP,wantN] of checks){
  const w=Array.from({length:k+1},(_,a)=>a===k?1n:BigInt(p-1)*BigInt(p)**BigInt(k-a-1));
  let P=0n,N=0n;
  const walk=(row,weight)=>{
    if(row.length<d){w.forEach((v,a)=>walk([...row,a],weight*v));return;}
    if(row.every((a,i)=>row.slice(i+1).every(b=>a+b>k)))P+=weight;
    if(row.reduce((a,b)=>a+b,0)>(d-1)*k)N+=weight;
  };
  walk([],1n);
  if(P!==wantP||N!==wantN)throw Error([p,k,d]);
}
```
