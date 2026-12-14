# Square copies count twice in the safe-prime divisor budget

The [short-arc extension](https://github.com/eliottcassidy2000/math/commit/ef87168c553aebcdf160929c33aa5d40f971563e) classifies boxes of large **raw** copy count. Here the split by sign gives a different certificate: it can force success with only about half as many active copies, provided most of them are squares. It also gives a rigid description of failure in its last two layers.

Let q=2r+1 be prime with r odd prime. Omit factor copies of residue 1 and let m be the number of square copies, n the number of nonsquare copies, counted with multiplicity. Assume n≥1. Put W=n+2m. Then:

1. If W≥r, the divisor residue set has two opposite points.
2. At W=r−1 or W=r−2, the only failures have all nonsquares in one generator's inverse pair {b,b⁻¹} and all squares in {b²,b⁻²}.
3. As a threshold based only on the two counts, W≥r is sharp: for any m,n with W≤r−1 the displayed two-direction choice fails, since its subset sum exponents lie in an interval of span W after sign flips.

This is a box theorem rather than a uniform successful-denominator theorem. All-square boxes are excluded from the statement because they fail regardless of copy count.

## Growth in the two sign layers

An involution among the copies gives opposite points immediately. In a failed box, each remaining nonsquare is a generator, so a nonsquare step grows any nonempty proper set by at least one. Process all nonsquares first. There are now two nonempty sign layers, each of which is a proper subset of its order-r coset: filling one would intersect the antipodal image of the other. A nonidentity square generates the subgroup of order r and therefore grows each layer by at least one. All prefix residue sets in this ordering are subsets of the final set and so stay opposite-free. Thus the opposite-free final set would satisfy
```
1+n+2m ≤ |D| ≤ r.
```
At W=r−1 there is no spare growth; at W=r−2 there is at most one.

## Equality and the penultimate layer

At W=r−1, a pair of nonsquares from different inverse classes already buys one extra point, since that pair has four subset products. Hence they all lie in the same inverse class, which can be made the unit step by changing the generator and flipping signs on copies. The flips just translate the full subset-sum set. There are an even number n≥2 of nonsquares here. Put any selected square step next after the unit interval [0,n]. Its least exponent is even, and a step of size at least four grows that interval by at least three, exceeding the square budget of two. For an interval of ℓ points on a cyclic group of order d, union with its shift of least size t gains min(t,ℓ,d−ℓ) points; here ℓ=n+1 and both ℓ and its complement have enough points. This forces every square's least exponent to be two.

At W=r−2 with n≥3 odd, there can be at most one disjoint pair of nonsquares from different inverse classes. For n≥5 the complete multipartite matching formula forces an inverse class of size at least n−1. For n=3 the three-class growth lemma in the [preceding boundary proof](https://github.com/eliottcassidy2000/math/commit/5fcb70b269da7e75b36f937a609941434daf66f6) excludes three different classes. If one nonsquare were outside the dominant class, orient the n−1 others to unit steps. Its least exponent would be odd and at least three; the union with its translate would add at least three points to the n-point interval, spending two spare units above the one-copy rate. This is impossible. The nonsquare set is therefore again [0,n] up to flips. A square step of least exponent at least four now adds at least four points to the interval, likewise spending two spare units. So all square steps again have least exponent two.

For the remaining case n=1 and W=r−2, we have m=(r−3)/2. If two square copies had distinct inverse classes, put them first within the square subgroup. Their four-point set, followed by ordinary growth of the other squares, would give at least m+2 points. Adding the single nonsquare doubles that cardinality across the sign layers, to at least r+1. Thus all square copies are in one inverse class. In its square coordinate they give I=[0,m]. Write the nonsquare as (1,t) in C₂×C_r. The two layers are I and t+I; missing opposites means these are disjoint in C_r. That forces least |t|=(r−1)/2, so 2t=±1 in C_r and the square direction is the square of the nonsquare generator, up to inversion. The empty-square case is immediate. This finishes both boundary layers. The converse follows from orienting the two directions positively in the same exponent coordinate.

For comparison, [parity-aware packet certificates](https://github.com/eliottcassidy2000/math/blob/main/research/erdos_straus_parity_packet_triples_and_quotients_20261214.md) also count both sign layers but optimize selected packets and are not equality classifications. The replay below works on inverse-class multisets; it prunes a lower-weight subtree only after it already contains opposites, which all descendants inherit. At q=47, it checks 650,693 boundary or threshold multisets after pruning. None of these results force all primes to have a favorable row, so [Erdős #242](https://www.erdosproblems.com/242) remains open.

```js
function scan(r){
 const L=2*r,F=(1n<<BigInt(L))-1n,V=[],stats={r,leaves:0,fail:0,below:0};
 const gen=Array.from({length:r},(_,i)=>i+1).filter(x=>x%2&&x!==r);
 function run(a,w,b,n){
  if(w>=r-2&&n){
   const opp=!!(b&(b>>BigInt(r)));
   const rule=gen.some(g=>V.every(x=>{const z=(g*x)%L;return Math.min(z,L-z)===(x%2?1:2);}));
   stats.leaves++;
   if(!opp)stats.fail++;
   if((w>=r&& !opp)||(w<r&&opp===rule))throw Error(JSON.stringify({r,w,V,rule,opp}));
  }
  for(let x=a;x<=r;x++){const t=w+(x%2?1:2);if(t>r)continue;
   const b1=b|(((b<<BigInt(x))|(b>>BigInt(L-x)))&F);
   if(w<r-2&&!!(b1&(b1>>BigInt(r)))){stats.below++;continue;}
   V.push(x);run(x,t,b1,n+(x%2));V.pop();
  }
 }
 run(1,0,1n,0);return stats;
}
for(const [r,l,f] of [[3,8,2],[5,40,8],[11,597,50],[23,650693,242]]){
  const z=scan(r);if(z.leaves!==l||z.fail!==f)throw Error(JSON.stringify(z));console.log(z);
}
```
