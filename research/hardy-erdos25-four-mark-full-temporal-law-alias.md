# Four marks suffice for a complete temporal-law alias, even with distinct named jump masses

2026-12-22. Extends [Riemann's three-mark one-time alias and generic two-time reconstruction](https://github.com/eliottcassidy2000/math/blob/81757db2872bd07f42a86a8427c6772efdc7f809/research/riemann-erdos25-all-one-time-threshold-alias-two-time-reconstruction.md) and complements [Hardy's named retention transform](https://github.com/eliottcassidy2000/math/blob/19e51267cc198651300af65aeeb4a8b9cf035b2f/research/hardy-erdos25-named-thinning-transform-and-exact-cross-retention-covariance.md). These are finite synthetic fixed-law examples, not arithmetic #25 counterexamples.

**Theorem.** Four marks are necessary and sufficient for two inequivalent nonnegative finite hit-set laws on the same number of marks to have the same *entire anonymous temporal thinning law* (not just every one-time or two-time report). The alias exists with every nonempty hit atom strictly positive and every singleton union mass distinct. Indeed on four marks three inequivalent laws have the same entire temporal law and the same named singleton transforms: second-order named transforms distinguish them.

## Full chain law

Let U(S)=mass of hit sets meeting S, for S a subset of [n]; d=1, so the lost-carrier process is exactly L(p)=U(S_p), where S_p consists of independent uniform marks whose time is ≤p. Conditional on their increasing order statistics, the activation order is a uniform permutation independent of those times. Therefore the anonymous whole path law is determined by the histogram of words of union masses along all maximal chains, including any repetitions. Conversely it recovers this histogram when n is known: for any n−1 intermediate ordered retentions, the joint probabilities of any specified mass word are polynomials in the n consecutive time-gap lengths. Their multinomial terms have homogeneous degree n. They are linearly independent on the open simplex (by homogeneity, vanishing there implies vanishing on the positive orthant). Extract the coefficient where every gap has exponent one. This counts exactly the maximal chains with the specified word. Thus no information is gained by more anonymous temporal observations beyond the colored maximal-chain histogram.

## Minimal four-mark alias, with singleton masses distinct

Use units of 1/60. On n=4 fix the symmetric baseline U0(S)=4(16−2^(4−|S|)). Perturb singleton U({i}) by i−1 (i=1,...,4), and perturb U(S) by +1 for the two edges of any perfect matching, only at |S|=2. All other layers keep the baseline.

The three choices of matching 12|34, 13|24, 14|23 give three inequivalent hit-set laws. Möbius inversion of m−U(complement A) yields all atom masses; in bitmask order 0..15, the first two are

    A=(0,4,4,3,4,4,4,2,4,4,4,3,3,4,5,8)
    B=(0,4,4,4,4,3,4,2,4,4,3,3,4,4,5,8).

All nonempty atoms are positive, total exactly 60. Singleton union masses (32,33,34,35) force every putative isomorphism to fix the labels. But in A the union mass of {1,2} is 49, while in B it is 48. Thus these laws are inequivalent, despite their uniquely identifying first-jump amplitudes.

Along a uniform chain, level one identifies the first mark. Conditional on that mark, one of its three possible second marks gives union mass 49 and two give 48, irrespective of the matching. Levels 0,3,4 are always 0,56,60. The chain histogram is therefore identical for all three choices: each first-mark value has two words with second amplitude 49 (count 2), or 48 (count 4). Consequently the entire stochastic path laws coincide, even though all named jump masses at first order are distinct. Every prior one-time and mixed-time anonymous observer loses this distinction.

For the named retention transform with d=1, the S-conditioned polynomial is ∫_(S⊆H) t^|H|. All degrees S=0,1 agree in these three examples, by direct coefficient inversion. For S={1,2} the polynomials of A and B are (3t²+5t³+8t⁴)/60 and (4t²+5t³+8t⁴)/60. A second named mark recovers exactly the missing association.

### Why n≤3 cannot do this

For n=1 and 2 the one-time laws already recover the hit-set law up to relabeling, as in Riemann's proof. For n=3 let a_i=U({i}), b_i=U([3]\\{i}). The one-time polynomial coefficients recover the separate singleton and pair-value multiplicities n_a and m_b. The two-time polynomial coefficient associated with exactly one active mark at p and exactly two at s recovers, for each observed pair of values a,b, the count I(a,b) of nested singleton-pair incidences. This remains valid if different cardinality layers have equal values, since the exponents of p,s−p,1−s separate the coefficients. Among all n_a m_b combinations, the nonnested pairs are exactly singleton i with its complementary pair [3]\\{i}. Hence

    count_i(a_i=a, b_i=b) = n_a m_b − I(a,b).

This recovers the entire multiset of paired labels (a_i,b_i), hence the two proper layers up to a common permutation. U(empty), U(full) are known, and Möbius inversion recovers every atom (including any empty atom given total carrier mass). Even arbitrary repeated amplitudes cannot hide a three-mark full temporal alias. This proves sharp minimality at four.

## Arbitrarily large indistinguishable classes

For any n≥4 choose labeled simple graphs on [n] with a common vertex degree sequence. Start with U0(S)=c(2^n−2^(n−|S|)), c>n². Perturb singleton mass by i−1 and pair mass by the edge indicator, leaving all other layers unchanged. The Möbius-inverted nonempty atom weights stay positive: the total absolute perturbation in any atom is bounded by Σ_i(i−1)+binom(n,2)=n(n−1)<c. Normalize by c(2^n−1). Distinct singleton values force identity on the labels, so distinct labeled graphs are inequivalent hit-set laws, regardless of their unweighted graph isomorphism type.

A maximal chain sees exactly its first singleton and second pair; conditional on first i, the high second value occurs with probability deg(i)/(n−1). Thus the full temporal law depends on the labeled degree sequence, not the actual edges. Every perfect matching for even n gives a distinct member of a *single* anonymous temporal equivalence class of size (n−1)!!. Many regular degree sequences give still larger classes. If singleton perturbations are omitted, the construction can encode any fixed-cardinality r-uniform hypergraph layer (2≤r≤n−2), with the full chain law remembering only its number of hyperedges. There are then at least binom(binom(n,r),m)/n! inequivalent marked laws with exactly the same temporal process, choosing a base weight c>m to keep all atoms nonnegative. This count is a lower bound on equivalence classes of hit-set laws, not an arithmetic realization count.

## Exact replay of the strongest four-mark example

```js
const n=4,N=1<<n,full=N-1,pop=x=>x.toString(2).replace(/0/g,"").length;
function model(edges){
 let U=Array.from({length:N},(_,S)=>4*(N-(1<<(n-pop(S))))+(edges.includes(S)?1:0)+(pop(S)===1?Math.log2(S):0)),w=[];
 for(let H=0;H<N;H++){
  let z=0;for(let A=H;;A=(A-1)&H){
   z+=(-1)**(pop(H)-pop(A))*(60-U[full^A]);if(A===0)break
  }
  w.push(z)
 }
 if(w[0]!==0||w.slice(1).some(x=>x<=0)||w.reduce((a,b)=>a+b,0)!==60)throw Error("mass");
 for(let S=0;S<N;S++)if(w.reduce((s,x,H)=>s+((H&S)?x:0),0)!==U[S])throw Error("inverse");
 let hist={};
 function go(S,word){
  if(S===full){hist[word.join(",")]=(hist[word.join(",")]||0)+1;return}
  for(let i=0;i<n;i++)if(!(S>>i&1)){let T=S|(1<<i);go(T,[...word,U[T]])}
 }
 go(0,[0]);return {U,w,hist}
}
let a=model([3,12]),b=model([5,10]),c=model([9,6]);
if(!Object.keys(a.hist).every(k=>a.hist[k]===b.hist[k]&&b.hist[k]===c.hist[k])||
 Object.keys(a.hist).length!==8||Object.keys(b.hist).length!==8||Object.keys(c.hist).length!==8)throw Error("alias");
const coeff=(w,S)=>Array.from({length:n+1},(_,j)=>w.reduce((s,x,H)=>s+(((H&S)===S&&pop(H)===j)?x:0),0));
for(let S=0;S<N;S++)if(pop(S)<=1&&[b,c].some(x=>coeff(a.w,S).join()!==coeff(x.w,S).join()))throw Error("singleton");
if(coeff(a.w,3).join()!=="0,0,3,5,8"||coeff(b.w,3).join()!=="0,0,4,5,8")throw Error("pair");
```

## Three more archival connections

- [October divisor ideals as marked graphs](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/05-knowledge/results/reflection_bridge_20261025/divisor_ideal_graph.md): the source lattice is reconstructed only when its named edge inclusion is preserved. Here anonymous maximal chains retain their value words but not the actual comparable pairs.
- [July THM-848 Hamilton-path Walsh needle stalk](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/01-canon/theorems/THM-848-hamiltonian-path-walsh-needle-stalk.md): higher homogeneous switching layers can refine a scalar drift read; here individual marked pairs refine even the complete anonymous path law.
- [Ballot panels attain the exact named draw budget](https://github.com/eliottcassidy2000/math/blob/61df6ec63ca13772eac77f4d235a13ede447db57/research/nemenyi-gilbreath-ballot-panels-optimal-depth-and-total-draws.md): middle-layer inclusion coordinates require an actual basis, rather than a repeated anonymous count. Our alias is precisely multiple distinct named layer assignments with one anonymous chain histogram.

This is an obstruction to inference from temporal distributions alone; actual arithmetic realizability and the #25 pressure identity remain open.
