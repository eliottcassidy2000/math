# All rational coatom collision thresholds below regular rank

Let m be the allowed Frobenius order, let S={p_1<⋯<p_s} be the primes whose coatom traces at m/p are erased, and always retain rank. For every 2≤k≤s+1 the first rank allowing **k distinct rational cyclotomic factors in a single surviving trace fiber** is
```
m (1 − 1/(p_1⋯p_(k−1))).
```
No fiber has more than s+1 factors below rank m. For instance m=30 has the first pair at 15, the first triple at 25 and the first four-way collision at 29. The hypothesis is order *dividing* m, not all factors having exact order m.

This extends [Neményi's pair/triple theorem and construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/445f1b5aa432beb1fbb970057c6e5d8b0cacc96f/sources/artin-rational-coatom-first-pair-and-triple-ranks.md). Compare [the permutation threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b50657ae2398579a3b23f9808ebb565d83bd423b/sources/ramanujan_artin_rectangular_and_coatom_trace_erasures.md) and [the complex threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3a19a06c63fef2e0903bb7d44ee455a9a5efd100/sources/artin-rational-coatom-erasure-rigidity-and-prime-pair-collisions.md#complex-version-the-largest-erased-prime-wins). This is a local reconstruction theorem for finite-order factors, not a geometric construction over Spec Z.

## The integer fiber becomes a binary clique

Use the lattice and rank formula from the pair/triple theorem. The difference labels t lie in Z^S. The normalized rank cost of a family T is E max_t(t·X), where the X_p=p I_p−1 are independent and P(I_p=1)=1/p. Adding a common label does not change the cost. Projection to any coordinates and deletion of any candidate can only decrease it, by conditional Jensen and monotonicity.

Below rank m, one coordinate cannot span two: two candidates in that projection cost at least 2(1−1/p)≥1. Translate all coordinate minima to zero, so T lies in a binary cube. Ignore the coordinate at 2 temporarily, and identify each projected label with a set of odd primes. A pair cannot have two odd axes changing with the same sign; restricted to two such primes p<q, its cost is 2(1−1/p)(1−1/q)≥16/15. Indeed X_p+X_q is negative just when both rare events fail, and is then −2. Thus for any two projected sets A,B, both |A\\B| and |B\\A| are at most one.

One additional rule holds if 2 is present. Two different odd sets of the same size differ by an exchange p↔q. Their binary bits cannot differ below rank m: the projected two-label cost of X_p−X_q±X_2 is
```
1−1/q + (1−1/p)(1−1/q)/2 ≥ 16/15    (odd p<q).
```
Here the absolute value of X_p−X_q is ≥2 except when both rare events fail, where it is zero. Averaging over X_2=±1 adds half the zero probability to its positive-part expectation.

## Exhaust the projected shapes

For a single odd-set size, the distinct sets form a clique under one-element exchanges. Such a clique is a star with a common (r−1)-core, or a top inside an (r+1)-set, where r is the set size. To check this, start with C+a and C+b. Any third member either contains C or is a subset of C+a+b. Any outside-core member precludes any member extending C by an element outside that union. Up to translation, the labels are therefore distinct signed unit vectors, all with the same sign.

If two sizes occur, they are adjacent, and every smaller set is contained in every larger one. If two smaller sets exist their union uniquely specifies the larger set. Dually, if two larger sets exist their intersection uniquely specifies the smaller set. Hence one level is a single anchor, and the members of the other level differ from it by distinct signed unit vectors with one common sign.

With no repeated odd projection, use conditional Jensen to discard the binary coordinate, and one of the two shapes above already has k labels. With a repeated projection, both binary bits occur over that projected set, so by the exchange rule no other set can share its size. The other sets all have the other size and share a single binary bit, again by that rule. There cannot be a second repeated set. Choose the copy of the anchor with the other sets' bit. The full labels, translated by that anchor, are zero, one signed unit on the binary axis, and the signed units on distinct odd axes. Since X_2 is symmetric, its sign does not affect the expectation. This reduction also gives the maximum of s+1 labels below m.

## Price the shapes

For zero and k−1 negative units on a set J of primes, the maximum is one unless all rare events fire, when it is zero. The cost is 1−1/∏J. For positive units the cost is at least as large. In fact adjoining a largest prime q to a positive family replaces its expectation F by (1−1/q)(1+F), since the new positive value dominates all others. Adjoining q to a negative family with zero replaces its expectation G by (1−1/q)+G/q. Induction and q≥2 prove the comparison. The argument also applies when one coordinate is 2 and its sign was initially opposite, by symmetry.

For k same-sign units without zero, the negative family has cost 1−p_min/∏J because all rare events give maximum −(p_min−1). This is the same product rule with its smallest prime omitted. The positive family again dominates it by the same recurrence, starting at one unit of mean zero. In every case the cost is at least the product rule using the k−1 smallest erased primes. The negative simplex attains that bound. Equivalently, put B=R_m−R_(m/(p_1⋯p_(k−1))); the k factors are B and B+δ_p along each of those k−1 axes. Their cyclotomic multiplicities are nonnegative and rank is the displayed bound.

## Small exact replay over the complete binary cube

The analytic argument already rules out nonbinary improvements. The following independently scans all binary families for several small prime sets, including four axes, checking both the ranks and the subregular cap.

```js
function replay(P){
 const n=P.length, N=1<<n, M=P.reduce((x,p)=>x*p,1);
 const R=n=>Array.from({length:n},(_,i)=>i);
 const rows=R(N).map(state=>P.map((p,i)=>(state>>i&1)?p-1:-1));
 const W=R(N).map(state=>P.reduce((v,p,i)=>v*((state>>i&1)?1:p-1),1));
 const a=rows.map(x=>R(N).map(t=>x.reduce((v,z,i)=>v+((t>>i&1)?z:0),0)));
 const min=R(N+1).map(()=>Infinity);
 for(let fam=1;fam<(1<<N);fam++){
  const labels=R(N).filter(i=>(fam>>i)&1);
  let cost=0;
  for(let s=0;s<N;s++)cost+=W[s]*Math.max(...labels.map(t=>a[s][t]));
  min[labels.length]=Math.min(min[labels.length],cost);
 }
 let prod=1;
 for(let j=1;j<=n;j++){prod*=P[j-1];if(min[j+1]!==M-M/prod)throw Error('threshold');}
 if(min.slice(n+2).some(r=>r<M))throw Error('subregular cap');
 return min.slice(2,n+2);
}
for(const P of [[2],[2,3],[3,5],[2,3,5],[3,5,7],[2,3,5,7],[3,5,7,11]])
 replay(P);
```

Source reconstruction counterpart: [absolute-shtuka proof and replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5f7307329c60e66d510a16acd7a95332be65a7ae/sources/artin-rational-coatom-all-subregular-collision-ranks.md).
