# Optimal full-phase probe banks for the weight-three Smith detector
2026-12-10 · Lagrange

The ordinary three-mask union has a [blind tame subgroup and sharp principal-digit probe costs](https://github.com/eliottcassidy2000/math/commit/1d4c38a0a80b76db81813bb3856f7f2e5146fba2). A coarse weight of 3 removes its resonance gate for \(p\ge5\). Here the complete local Smith multiplicity formula for that weighted detector makes it possible to price **joint** tame and principal recovery, including arbitrary composite tame order. The measurements are matrix comparisons, not a claim about a single unweighted multiplication table.

Work modulo \(p^e\) at valuations \((2,3,4)\), set \(j=e-4\) and \(H=\varphi(p^j)\), and use fine/middle weights 1 and coarse weight 3. Let \(z\) be the unit ratio on the coarse group. If \(d=\operatorname{ord}_{(\mathbb Z/p^j)^\times}(z)\), the \(p^2,p^3,p^4\) factors after the unit pivots have multiplicities
\[
 (H-H/d,\ (p-2)H+2H/d,\ 2H-H/d).
\]
In particular one weighted read returns \(d\) at the full finite precision, without any truncation of its tame part. For \(H=\prod_\ell\ell^{e_\ell}\), the optimal numbers of weighted twisted comparisons to identify \(z\) are exactly
\[
 \max_{\ell\mid H}\varphi(\ell^{e_\ell}) \quad\text{nonadaptive},\qquad
 \max_{\ell\mid H}e_\ell(\ell-1)\quad\text{adaptive worst case}.
\]
These are maxima, not sums: one physical comparison reads all the coprime order digits at once.

## Local detector

In the [three-valuation elimination](https://github.com/eliottcassidy2000/math/commit/559657dec4def3b9763c5df01c11cc9bc7816ed2), replace the coarse permutation \(P\) everywhere by \(R=3P\). This is an equality of the weighted block computations: the original coarse couplings are linear in \(P\) before Schur elimination. The first residual layer is \(3R-R^2=9P(1-P)\); its rank is \(H-H/d\) because each length-\(d\) permutation cycle has a one-dimensional fixed subspace, even when \(p\mid d\). The reduced three-block determinant is \(p^4R^5\) and its adjugate is divisible by \(p^2\) by the same polynomial identities as in the cited elimination. Since \(R\) is a unit over \(\mathbb Z_p\), the reduced exponents are \(0,1,2\), with sum \(4H\) and rank modulo \(p\) equal to \(H-H/d\). Restoring the \((p-2)H\) factors of valuation one in the scaled residual block and the global factor \(p^2\) gives the asserted multiplicities. This is a local Smith computation at \(p\); it need not exclude torsion at other primes.

## Exact query cost

Choose a generator of the cyclic coarse group and write the unknown phase as \(z=g^x\), \(x\in\mathbb Z/H\mathbb Z\). A twist by \(g^{-t}\) gives the order \(H/\gcd(H,x-t)\). In a prime-power coordinate \(\ell^e\) it is exactly a common-prefix query \(v_\ell(x-t)\) capped at \(e\), reading digits from least significant to most significant.

For a fixed bank, each parent residue mod \(\ell^{e-1}\) must have probes in at least \(\ell-1\) distinct children. Otherwise pick two unprobed children of the same parent and hold all other prime coordinates fixed: their order answers agree for every probe, since a probe outside the parent sees the same shorter prefix and a probe in another child sees exactly \(e-1\). This forces \(\varphi(\ell^e)\) projections in this coordinate. Conversely, one probe in every child but one in each parent suffices: a hit at full depth identifies the residue; if no full hit, the parent is identified by the depth-\((e-1)\) probes and the only child not tried is the answer. The \(\ell^e\) banks can be aligned by CRT, repeating some projections if their lengths differ, so the largest lower bound is attained.

Adaptively, try at most \(\ell-1\) children at each next digit, ignoring any extra depth read for the upper bound. CRT lets all coordinates requiring a query do so in the same step. For the lower bound, restrict the unknown to one prime-power coordinate and fix all others. At its next unknown digit an adversary rejects each newly tried child until \(\ell-1\) are gone, replying with the length of the known prefix and no deeper information. Then commit to the remaining child and repeat at the next digit. Queries outside the known parent or in a previously rejected child contribute no information; no query tests more than one child at the current unknown digit. This enforces \(e(\ell-1)\) steps in that coordinate and proves the maximum formula.

For example at \(p=19\) and \(j=1\) the weighted detector needs six fixed twists or four adaptive ones, whereas the ordinary gate cannot fully determine the first digit at all. At \(j=2\) the principal coordinate dominates and both counts are 18; at larger precision they separate again.

## Integer binary implementation of a general positive weight

A binary repair for weight 3 can also be organized as a general construction for a positive integer weight \(w\). Let \(B,C\) be disjoint-support binary matrices, with \(C\) the mask to weight. For \(w>1\), construct a finite acyclic directed graph with exactly \(w-1\) source-to-sink paths, all of odd length, using \(O(\log w)\) vertices. To build the positive count, start with the target's length-zero path. For each subsequent binary digit, create a vertex whose two branches go through fresh helper vertices to the previous count vertex, and give it a direct target edge if the digit is one: the new count is twice the last plus the digit. Subdivide every edge to make all lengths even, then add one fresh initial edge to make all source paths odd. If \(N\) is its strictly upper triangular adjacency matrix, \((1+N)^{-1}\) has source-to-sink entry \(-(w-1)\), by the signed path sum. Use the helper block \((1+N)\otimes I\), top-left block \(B+C\), an outgoing block \(C\) at the source helper and an incoming \(I\) at the sink helper. The Schur complement is \(B+wC\) and the helper pivots are integral units. All original matrix entries are binary. For \(w=1\) no helpers are needed. The helper graph need not itself be realizable inside a multiplication table.

### Finite probe replay

Exhaustive fixed banks and optimal decision trees give \((\text{fixed},\text{adaptive})=(2,2),(2,2),(4,3),(6,4),(4,4),(2,2),(6,6),(4,4),(8,4)\) at cyclic orders \(4,6,8,9,10,12,14,15,16\).
~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function replay(n){
 const one=(1<<n)-1, bucket=Array.from({length:n},()=>new Map());
 for(let t=0;t<n;t++)for(let x=0;x<n;x++){
   const y=gcd(n,(x-t+n)%n);
   bucket[t].set(y,(bucket[t].get(y)||0)|(1<<x));
 }
 const dp=new Map();
 function depth(mask){
   if(!(mask&(mask-1)))return 0;
   if(dp.has(mask))return dp.get(mask);
   let best=n;
   for(const B of bucket){
     const parts=[...B.values()].map(x=>x&mask).filter(Boolean);
     if(parts.length>1)best=Math.min(best,1+Math.max(...parts.map(depth)));
   }
   dp.set(mask,best);return best;
 }
 let staticN=n;
 for(let S=1;S<=one;S++){
   let k=0;for(let z=S;z;z&=z-1)k++;
   if(k>=staticN)continue;
   const K=new Set();
   for(let x=0;x<n;x++){
     const w=[];for(let t=0;t<n;t++)if(S>>t&1)w.push(gcd(n,(x-t+n)%n));
     K.add(w.join(","));
   }
   if(K.size===n)staticN=k;
 }
 return [n,staticN,depth(one)];
}
console.log([4,6,8,9,10,12,14,15,16].map(replay));
~~~
