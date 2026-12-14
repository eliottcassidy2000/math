# Growing-wheel endpoint residues have a half-logarithmic fair register

In the [Perez Ibarra–Flores Rodriguez growing-wheel random set](https://arxiv.org/html/2612.17568v1), write G_m for the m-th retained integer (changing between one- and zero-based indexing has no effect on the estimates). Let N=2^j, and reveal the entire selection through G_(N/2). For any fixed η>0, the odd residue of G_N modulo 2^k with k≤(1/2−η)j is asymptotically uniform in conditional total variation, with summable mean error along j. This remains true **jointly with the block and the old wheel unit**, in the sense that the comparison law retains their true joint marginal and makes the dyadic residue independent of them. Conversely if k≥(1/2+η)j, the conditional distance of even the dyadic marginal from uniform tends to one. These are model results, not statements about prime endings.

## Period histogram, not a one-sign pairing

Use the [dyadic-pulse argument](https://github.com/eliottcassidy2000/math/commit/75d1c0d780589edfc9aef2360454bd7b4fe2f9f6). Given the revealed past, start from its final success and count n=N/2 further successes. If i indexes a fresh sieve survivor, let w_i=q_i f_i(n−1), with f_i the distribution of the earlier fresh success count. The central expected-count strip is within sqrt(n) log n of n; its omitted mass is exp(−Ω(log² n)) by Chernoff. Inside it, Fourier inversion gives sup f_i=O(n^−1/2), while sup |f_i(t+1)−f_i(t)|=O(n^−1) since the adjacent difference adds |1−exp(it)| to the standard Gaussian majorant. The recursion f_(i+1)(t)−f_i(t)=q_i(f_i(t−1)−f_i(t)) and the strip's total q-mass give variation O(log n/sqrt(n)). Inside each block q_i decreases, so multiplying by q_i preserves this bound up to constants and an endpoint term. In particular the same bound applies to w_i. These are the inputs to the original mod-four argument, not new independence assumptions.

In a block with wheel Q=2Q_odd, the labeled pairs (unit mod Q, odd residue mod 2^k) occur exactly once each in a full candidate period of R=φ(Q)·2^(k−1) survivors. This is the ordinary CRT, since the two labels agree exactly on their overlapping mod-two coordinate. Partition the central strip in each block into full candidate periods and a remainder. Replace weights in a full period by their average. The L1 discrepancy there is bounded by R times the sum of absolute successive differences within that period. The remainder can be redistributed uniformly at L1 cost at most 2R max_i w_i. Thus the block's joint histogram is close to uniform in both labels. To retain its *actual* unit distribution rather than uniformize it, project both measures to their unit marginal, tensor the resulting marginal with the uniform odd-residue law, and use the triangle inequality; the resulting error is at most twice the first error. Restore the tail at its original marginal cost.

Unless the revealed starting expected rank is outside [N/4,3N/4], all central candidate locations are comparable to N log N by [§9.1(F4) of the preprint](https://arxiv.org/html/2612.17568v1#S9.SS1), and lie in O(1) blocks. The exceptional starting event costs exp(−Ω(N)). The sieve cutoff in §1.3 and Q≤4^A give Q=N^o(1) there. Hence the mean conditional distance, even keeping block and unit, is
```
 O(2^k N^(−1/2+o(1))) + exp(−Ω(log² N)).
```
For deterministic k_j≤(1/2−η)j this is summable.

## Matching obstruction in the exponent

The central strip has physical length O(sqrt(N) log² N + max Q). In fact (F4) bounds its length by its q-mass times O(log N), plus O(Q) on each of O(1) blocks. Regardless of phase, there are at most that length plus one possible residue classes in the strip. For k≥(1/2+η)j, their fraction among the 2^(k−1) odd residues tends to zero whereas their actual conditional mass tends to one. This proves the claimed TV obstruction. It does not identify the critical polylogarithmic window around k=j/2.

## Coupling consequence

On an extension of the probability space, at each j use a maximal coupling conditional on the already exposed retention process and on all earlier auxiliary coins. Compare the actual pair (block, unit, dyadic residue) with the product reference above. The new ideal residue has a uniform distribution independent of the past and of the reference labels at that step. Coupling failure probabilities are summable, so almost surely only finitely many ideal residues differ from the actual ones. Do not read this as conditional independence from the *future* wheel labels.

Take at least two low bits. The actual normalized gap apex at depth 2^j−1 equals (G_(2^j)−G_0)/2 mod 2 for all sufficiently large j, by the all-ones Pascal row and Theorem 1.2 of the preprint. The fixed initial residue is already known at the first coupling. The dyadic apices therefore agree eventually with an iid fair sequence, not just with limiting fair frequencies. Standard iid fluctuation laws (including the CLT for the centered count, and the law of the iterated logarithm) transfer through this finite discrepancy. The separate [finite-anchor lifting result](https://github.com/eliottcassidy2000/math/commit/2cf2d900a4abac343b8cb2519308b450b06abeb8) uses those binary-tail pulses to control a prepended point; it does not assert a prime law. Compare the [actual-prime phase corridor](https://github.com/eliottcassidy2000/math/commit/2e0aea3070e587d074b73379bd5a2595f2a20ba7), whose telescoping is deterministic but provides no conditional endpoint distribution.

**Replay.** Thirty-six complete residue orbits and 11,232 chopped-period histogram bounds. The analytic probability estimate uses the independent Bernoulli assumption; the replay checks the flattening arithmetic only.

```js
// Node.js. Exact residue orbits and histogram bound at arbitrary cutoffs.
const gcd=(a,b)=>b?gcd(b,a%b):a;
let orbits=0,histograms=0;
for(const Q of [2,6,10,30,42,210])for(let k=1;k<=6;k++){
 const M=2**k, L=Q*M/2, A=[];
 for(let x=0;x<L;x++)if(gcd(x,Q)===1)A.push([x%Q,x%M]);
 const R=A.length;
 if(new Set(A.map(x=>x.join(":"))).size!==R)throw Error("CRT orbit");
 orbits++;
 for(let offset=0;offset<13;offset++)for(let trial=1;trial<=24;trial++){
  const len=(R*(trial%3))+((11*offset+13*trial)%R);
  const w=Array.from({length:len},(_,s)=>1+((s*123+trial*93+offset*7)^(s*s+trial))%127);
  const buckets=new Map(A.map(x=>[x.join(":"),0]));
  for(let s=0;s<len;s++){const key=A[(s+offset)%R].join(":");buckets.set(key,buckets.get(key)+w[s]);}
  const mass=w.reduce((a,b)=>a+b,0);
  const scaleTV=[...buckets.values()].reduce((a,b)=>a+Math.abs(R*b-mass),0);
  const variation=w.slice(1).reduce((z,v,s)=>z+Math.abs(v-w[s]),0);
  const peak=Math.max(0,...w);
  if(scaleTV>2*R*R*(peak+variation))throw Error("period flattening");
  histograms++;
 }
}
console.log({orbits,histograms});
```
