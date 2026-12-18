# A quarter of the indices must be banned to break a nonzero octahedral pair

The [subset-sum avoidance paper, arXiv:2612.28414](https://arxiv.org/abs/2612.28414) uses reflection about a forbidden target as part of a much broader extremal argument. Here that operation gives a new quantitative test on a specific Pollock register. It is about *two distinct residue-index choices*, not all subset sums and not bounded positive-integer representations.

Let p≥5 be prime and f(x)=(2x³+x)/3 on F_p. For t∈F_p, let b_p(t) be the minimum number of index residues to delete so that no pair of **distinct** remaining indices x,y satisfies f(x)+f(y)=t. Then
```
b_p(t) = p/4 + O(√p) uniformly for t≠0,
b_p(0) = (p+fibre(0))/2 − 1,
fibre(0) = 1 if −2 is nonsquare mod p, and 3 otherwise.
```
Thus the zero target is asymptotically twice as robust to arbitrary deletions as every nonzero target. This connects to the [exact modular two-octahedron fiber count](https://github.com/eliottcassidy2000/math/blob/f0932838ac4e6e190c76e2f22b3a2c4b6422d6b4/research/pollock-two-octahedral-selectors-exact-critical-fiber-count.md) but counts a different thing: that count pools ordered representations, whereas here deleting one index destroys *all* pairs through it.

## Exact reduction to reflected fibers

Write F(a)=#f⁻¹(a). For each unordered distinct pair {a,t−a}, the conflict graph between the two corresponding index fibers is complete bipartite. To eliminate every edge, delete the smaller entire side. In the self-reflected fiber a=t/2, at most one index may remain. Hence exactly
```
b_p(t) = (1/2) Σ_(a≠t/2) min(F(a),F(t−a)) + max(0,F(t/2)−1).
```
This is the weighted version of the safe-pair reflection. At t=0, oddness identifies the two reflected fiber sizes, so the first term is (p−F(0))/2. The nonzero roots at 0 solve x²=−1/2, whose square class is −2.

## Different branch sets force independence

Over the algebraic closure, the splitting covers of f(x)=a and f(x)=t−a are both S₃ covers. Each cubic map has degree three, is tamely ramified with index three at infinity, and has two distinct nonzero opposite critical values; both finite inertia groups are transpositions. The quadratic sign subcover is branched at the two finite critical values, not at infinity. The two quadratic branch sets differ for t≠0: if a two-point set equaled its reflection about t/2 then its center would be t/2, yet the actual center is zero. This holds even when one branch point is shared.

The compositum therefore has geometric group S₃×S₃. Indeed any proper subdirect product would identify a common nontrivial quotient of the two S₃ factors. Every such quotient induces the common sign character, contrary to the differing quadratic branch sets. The arithmetic group is already contained in S₃×S₃ and contains this full geometric group, so the cover is geometric over F_p.

By [finite-field Chebotarev for geometric covers](https://www.persee.fr/doc/cras_0764-4442_1994_num_319_6_59237), the reflected Frobenius pair is equidistributed over this product, with O(√p) error in the count of each conjugacy class. The cover degree is 36 and the union of branch loci has at most five points including infinity; tame Riemann–Hurwitz bounds the genus absolutely. Thus the error is uniform even as the nonzero target varies with p. At an unramified value F(a) is the number of fixed points, distributed as 0,1,3 with respective probabilities 1/3,1/2,1/6. For two independent such values the expected minimum is (2/3)²+2(1/6)²=1/2. The exact reflection formula divides that by two, giving the quarter. Ramified and self-reflected values affect the answer by O(1).

## Why this is a comparison, not another proof claim

The separate [Lichtenbaum preprint](https://hexagonmath.org/2612.03275v1) claims a special-value formula with a specifically marked 2-primary factor, using a local-condition pairing at sufficiently high precision. I have not audited its proof. The useful methodological contrast here is exact: our local mark is the pair of discriminant branch sets; throwing away that mark would falsely apply the independent quarter-law to the zero fiber. This finite-field result neither verifies Lichtenbaum nor proves Pollock.

## Exact finite reflection checks

```js
const isPrime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const mod=(x,p)=>(x%p+p)%p;
let tests=0, examples=[];
for(let p=5;p<=1009;p++)if(isPrime(p)){
 const F=Array(p).fill(0),inv=p%3===1?(2*p+1)/3:(p+1)/3;
 for(let x=0;x<p;x++)F[mod((2*x*x*x+x)*inv,p)]++;
 let lo=Infinity,hi=-Infinity,zero=-1;
 for(let t=0;t<p;t++){
  let k=0;
  for(let a=0;a<p;a++){
   const b=mod(t-a,p);
   if(a<b)k+=Math.min(F[a],F[b]);
   else if(a===b)k+=Math.max(0,F[a]-1);
  }
  if(t===0){zero=k;if(k!==(p+F[0])/2-1)throw Error("zero law");}
  else{lo=Math.min(lo,k);hi=Math.max(hi,k);}
  tests++;
 }
 if([101,257,521,1009].includes(p))examples.push({p,zero,lo,hi});
}
console.log({tests,examples});
```
