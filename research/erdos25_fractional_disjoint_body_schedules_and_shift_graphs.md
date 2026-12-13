# Erdős #25: gluing density through fractional disjoint-body schedules

The [private-tag delay theorem](https://github.com/eliottcassidy2000/math/blob/5ad22e30db9884e983ad8be029746b54a9a2c8f9/research/erdos25_full_body_delay_private_tag_polynomial_size.md) proves natural and logarithmic density equal to unactivated Haar mass for pairwise disjoint body supports. Here the full system can have intersecting supports and even unbounded ordinary coloring number. Like the [variable-depth first-owner guard](https://github.com/eliottcassidy2000/math/blob/c9863b5ea40608c0d3f89114492aa739c1cbeaf5/05-knowledge/results/erdos25_variable_depth_first_owner_guards_erdos_20261213.md), the argument retains a finite first-owner mark; unlike that guard it charges a late witness by a probability of inclusion, not by the sum of its quotient startup addresses. The [unrestricted #25](https://www.erdosproblems.com/25) remains open.

## A transfer lemma for late witnesses

Write E_i for the delayed hits of rule i on positive integers, and U_i for its corresponding unactivated cylinder in the profinite completion of the integers. Fix a finite prefix F, with U_F the union of its cylinders. An integer sufficiently large has the same membership in the delayed prefix as in the periodic prefix. Consider a random countable subfamily J of the rules *outside* F such that every remaining rule has probability at least δ_F of being kept and almost surely its delayed union has the chosen density (ordinary or logarithmic) equal to μ(U_J). Require the membership indicators of rules in J to be measurable; then all union/count functions below are measurable.

A selected union having this equality also has the correct density on intersection with any fixed periodic test. Indeed its finite prefixes increase to it; the density of the difference from a finite prefix is the difference of the two densities, which tends to zero by Haar continuity. Intersect with the periodic test and sandwich its density between the finite periodic approximation and this vanishing upper error. This argument is needed: equality of isolated densities would not in general pass to intersections or unions.

For every integer hitting a late rule but passing the finite periodic prefix, choose its first actual late witness in the fixed enumeration. The selected union sees it with probability at least δ_F. Average the inequality over n (ordinary or harmonic) and then apply bounded convergence over J at fixed F, using the preceding periodic-test lemma. It follows that
```
upper density of {actual late hits outside the periodic prefix}
   ≤ (1/δ_F) E[ μ(U_J \ U_F) ]
   ≤ μ(U_all \ U_F)/δ_F .
```
A finite initial set of integers on which the delayed prefix and periodic prefix differ is negligible. If a sequence of increasing prefixes makes the first bound tend to zero, the global density exists and matches Haar. In particular a uniform δ>0 suffices. No interchange of upper density with a countable sum of subfamilies is used. The sharper first bound also permits retention probabilities deteriorating with the prefix if the residual Haar mass falls faster.

## Fractional body theorem

Let rule i in body j have modulus `C d_i r_i`, with `d_i|D_j`, arbitrary residue and activation at least its modulus. All tags r_i are distinct primes outside the core C and **all** bodies. Body primes avoid C but need not avoid other bodies. Suppose `D_j≤K r_i^B` for fixed K,B on rules with d_i>1. On bodies, join two distinct vertices when their body moduli share a prime. If there is a random independent set retaining each body with probability at least δ>0, then global natural and logarithmic densities both exist and equal the corresponding unactivated Haar masses.

Indeed select rules from retained bodies after removing the fixed finite prefix. Every realization has disjoint body supports and inherits all hypotheses of the [delay theorem](https://github.com/eliottcassidy2000/math/blob/5ad22e30db9884e983ad8be029746b54a9a2c8f9/research/erdos25_full_body_delay_private_tag_polynomial_size.md); apply the transfer lemma. The countable random-set condition follows if all finite induced body graphs have a uniformly bounded fractional chromatic number: for each finite initial graph take its weighted independent-set cover as a probability law with marginals at least δ, extend by zeros, and choose a diagonal limit of the finite cylinder probabilities. The limit still excludes each conflicting pair and retains each coordinate with its prescribed lower bound. The same proof gives logarithmic density under the earlier weighted log-delay criterion in place of polynomial size, since the nonnegative global delay budget also bounds every selected subfamily.

## An explicit arithmetic separation from every finite coloring

Take the disjoint union of shift graphs on the ordered sets [M], for M tending to infinity. Vertices of one graph are `(i,j), i<j`, and `(i,j)` conflicts with `(j,k)` for i<j<k. Independently color the underlying positions by fair bits and retain pairs `0→1`. Retention is 1/4 for every body and no selected pairs conflict. In contrast, q proper colors give M different subsets of the q colors: use at i the colors of all outgoing vertices `(i,j)`. For i<j the color of `(i,j)` belongs to i's subset but not j's. Thus q≥ceil(log₂ M), attained by coloring by the most significant bit where the binary names i and j differ.

The fractional retention 1/4 is even sharp on the unbounded union. In any independent set assign position i a bit X_i indicating whether it has an outgoing selected pair. Every selected `(i,j)` then has `X_i=1,X_j=0`. In a putative schedule with a uniform margin δ, bin the marginal probabilities E X_i into k bins of width 1/k and take m≥M/k positions in one bin. For i<j there, `2 P(X_i=1,X_j=0)=P(X_i≠X_j)+E X_i−E X_j`. Averaging over these pairs, the disagreement probability is at most m/[2(m−1)] (a deterministic labeling splits the m positions into two parts). Consequently `δ≤m/[4(m−1)]+1/(2k)`. Taking k about sqrt(M) proves sharpness as M grows.

Realize the graph arithmetically with a separate prime for each conflict edge, included in both incident bodies, and give each vertex its own selector prime ℓ_j. Choose all those primes from a set of convergent reciprocal sum and arrange `Σ 1/ℓ_j<1/2`. Take C=1 and always use the full d_i=D_j. For each body residue with selector value zero choose a disjoint divergent-reciprocal pool of remaining tag primes all bigger than D_j; the complement of the reserved primes has divergent reciprocal sum and can be split into countably many divergent pools by allocating finite chunks in a round-robin exhaustion. Attach one rule per tag, prescribing that body residue and tag residue zero, and use activation equal to the modulus. Moduli are distinct and `D_j<r_i`. Every actual rule in a body uses its body-edge primes; the ordinary coloring obstruction does not arise from dummy primes.

For Haar-almost every point, the union of a body's cylinders is exactly the selector-zero event: on each of its finitely many indicated residues, the infinitely many independent tag tests have divergent total hit probability. Across bodies the selector events are independent, so global survivor Haar mass (and both actual densities) is the strictly positive product `∏(1−1/ℓ_j)`. Meanwhile the reciprocal sum of the actual moduli diverges, even within one tag pool. Neither finite pairwise-disjoint decomposition nor a summable-modulus argument covers the example.

## Comparison with laminar screens

[Parmenides's independent laminar-screen argument](https://github.com/eliottcassidy2000/abstract-structures/blob/bd5d2421b52897801d2f6fff4a5830dca497b81c/abstract-concepts/erdos25-laminar-screens-without-body-or-sparse-moduli.md) uses the same first-witness averaging principle with a different base class, and also has a mass-priced version. The shift-graph construction here is outside both laminar variants. In any fixed body-residue tag pool, the rule cylinders are pairwise compatible but incomparable (their distinct private tags can all be set to zero). A laminar screen contains at most one rule of that pool. Thus uniform retention is impossible. Even a mass-priced laminar cover must pay at least the sum of the measures of the pool's cylinders: charge each screen to its unique selected pool rule, and use its union mass as an upper bound for that rule's charge. Coverage at weight at least one for each rule makes this bill infinite. Conversely an arbitrary laminar screen need not have any private-tag representation in the present theorem. The base criteria complement one another rather than replacing one another.

## Replay of the finite shift schedules

All binary schedules through M=14: 32,764 cuts, 2,588,668 incidence checks. Also checks the claimed deterministic edge coloring on each graph.

```js
let decisions=0, incidences=0;
for(let M=2;M<=14;M++){
 const V=[];
 for(let i=0;i<M;i++)for(let j=i+1;j<M;j++)V.push([i,j]);
 const select=Array(V.length).fill(0);
 const bounds=V.map(([i,j])=>Math.floor(Math.log2(i^j)));
 for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
  if((V[i][1]===V[j][0]||V[j][1]===V[i][0])&&bounds[i]===bounds[j])
    throw Error("deterministic coloring");
 }
 for(let m=0;m<2**M;m++){
  const seenIn=new Set(),seenOut=new Set();
  for(let k=0;k<V.length;k++){
   const [i,j]=V[k]; incidences++;
   if((m>>i&1)===0&&(m>>j&1)===1){
    select[k]++;seenOut.add(i);seenIn.add(j);
   }
  }
  if([...seenIn].some(i=>seenOut.has(i)))throw Error("schedule conflict");
  decisions++;
 }
 if(select.some(a=>a!==2**(M-2)))throw Error("retention");
}
if(decisions!==32764||incidences!==2588668)throw Error([decisions,incidences]);
```
