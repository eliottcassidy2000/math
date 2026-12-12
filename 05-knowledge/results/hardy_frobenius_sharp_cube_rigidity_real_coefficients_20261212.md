# Rigidity at the sharp powered-spectrum threshold, and the real-coefficient split

This strengthens [Hadamard's exact recovery threshold](https://github.com/eliottcassidy2000/math/commit/8dcf2f9591f1387976f1d76ebe90ce920918661e). Fix a finite nonempty list D of positive power degrees and let τ be its minimum prime hitting-set size. Assume τ is finite. At rank 2^(τ−1), every ambiguity is, up to multiplying both spectra by one scalar and exchanging sides, the pair of parity halves of a cube:
```
{ alpha * product(g_i^e_i) : e in {0,1}^tau, sum(e) even }
{ alpha * product(g_i^e_i) : e in {0,1}^tau, sum(e) odd  } .
```
The g_i are nontrivial roots of unity of **pairwise coprime orders**. A cube works exactly when each degree in D is a multiple of at least one entire order ord(g_i). An axis can use more than one prime coordinate, but different axes use disjoint sets of primes. At this rank there is no common padding and no multiplicity.

**Real-coefficient consequence.** At the sharp complex rank there is an ambiguity with both polynomials real if and only if τ is even or some minimum prime hitting set contains 2. In particular degrees 3,5,7 recover every real-coefficient rank-four polynomial with nonzero roots, though complex rank four can already fail. Degrees 2,3,5 allow a real-coefficient rank-four ambiguity. We do not determine the first failing larger real rank when the sharp complex rank is excluded.

## 1. Equality in the integer marginal bound

Work in a finite Cartesian product. A signed integer array with all marginals on fewer than k coordinates zero has nonzero positive and negative masses each at least 2^(k−1), as in the threshold proof. At equality the following stronger description holds. Select k primary coordinates. Each has two levels; the projection of the support onto the selected coordinates is the entire binary k-cube bijectively, with parity signs. Each other coordinate is constant or a two-valued copy (possibly reversed) of one primary coordinate.

Prove this by induction. For k=1 equality gives one +1 point and one −1 point, and a coordinate distinguishing them serves as the primary coordinate. For k≥2 choose a nonconstant coordinate. Each nonzero slice has all marginals on fewer than k−1 coordinates zero, so equality forces precisely two slices, each itself at equality. Choose k−1 primary coordinates for the first slice using induction. The marginal retaining exactly these coordinates, but not the sliced one, is zero. In the second slice it must cancel the `2^(k−1)` individual signed unit entries in that projection. Its positive plus negative mass is exactly `2^(k−1)`, so it has one opposite unit per projected location and nothing else. Adding the sliced coordinate gives the promised primary cube.

Every nonconstant coordinate has exactly two levels by the same slicing lower bound. Regard a secondary coordinate's binary indicator as a function f with values ±1 on the primary cube. For each product of at most k−2 primary coordinate signs, the corresponding moment of `parity * f` vanishes (use the marginal keeping those coordinates and the secondary one). Equivalently the Fourier coefficients of f on sets of size at least two vanish. Thus f is affine in the primary signs. An affine ±1-valued function is constant or a signed single coordinate: square it and compare coefficients of pair products and then linear terms. This proves the description.

## 2. Translate back to records of powers

At sharp rank subtract the spectra and group by root-of-unity ratios. Each nonzero torsion packet separately satisfies the marginal equations from the prime hitting argument, and therefore separately costs at least the sharp rank. So there is exactly one packet and no cancelled entries. Splitting it into prime-power coordinates gives the cube above with k=τ. Bundle all coordinates copying one primary bit into an axis g_i, normalizing all flags at their zero endpoint into alpha. The orders on different axes are coprime because their prime coordinates are disjoint.

Raising to a degree d collapses the parity pair iff at least one g_i^d=1: if none collapses, the coprime-order groups still make all cube vertices distinct. If one collapses, toggle that coordinate to pair every positive and negative vertex. This also confirms determinant equality for τ≥2.

## 3. Impose real coefficients

The one packet assertion implies that conjugation acts inside the support of an equality example if both lists are real. Starting at alpha, its conjugate must equal `alpha * product(g_i^delta_i)` with delta_i∈{0,1}. Since roots of unity invert under conjugation, the induced action is `e_i -> delta_i−e_i` in each cyclic axis. If the order is greater than two, preserving {0,1} forces delta_i=1. For order two, either value works. The two parity classes are preserved separately exactly when the number of flips is even.

If τ is odd, a real example therefore needs an axis of exact order two. Choosing one prime divisor of each axis order then produces a minimum hitting set containing 2. Conversely, if τ is even, choose prime-order axes from any minimum hitting set and flip them all; if τ is odd and the hitting set contains 2, leave that axis unflipped and flip the others. Choose alpha to satisfy the required conjugate ratio (a suitable root of unity does it). This gives the claimed examples. Real coefficients at one point are not a guarantee of realizability as a global sheaf or as a geometric Frobenius spectrum.

## Small replay

Enumerate disjoint pairs of four-element subsets in a four-coordinate binary product with equal two-coordinate marginals. All 20 pairs have the asserted primary three-cube and one constant or copied coordinate.
```js
const N=16,keys=new Map(),cts={disjointMinimumPairs:0,exception:0};
const pairs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push([i,j]);
const pow=Array.from({length:N},(_,i)=>1<<i);
function subset(s){return pow.flatMap((b,i)=>s&b?[i]:[]);}
for(let m=0;m<1<<N;m++){
 const S=subset(m);if(S.length!==4)continue;
 const sig=pairs.map(([i,j])=>{const C=[0,0,0,0];for(const x of S)C[((x>>i)&1)+2*((x>>j)&1)]++;return C.join('');}).join(':');
 const group=keys.get(sig)||[];
 for(const [m0,T] of group)if(!(m&m0)){
  cts.disjointMinimumPairs++;
  const Z=[...S,...T];
  let ok=false;
  for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let c=b+1;c<4;c++){
   const bits=x=>[a,b,c].map(i=>x>>i&1);
   if(new Set(Z.map(x=>bits(x).join(''))).size!==8)continue;
   const parity=x=>bits(x).reduce((x,y)=>x^y,0);
   if(!S.every(x=>parity(x)===parity(S[0]))||!T.every(x=>parity(x)!==parity(S[0])))continue;
   const d=6-a-b-c;
   if([0,1,2,3].some(i=>[0,1].some(e=>Z.every(x=>((x>>d)&1)===(i===3?e:bits(x)[i]^e)))))ok=true;
  }
  if(!ok)cts.exception++;
 }
 group.push([m,S]);keys.set(sig,group);
}
if(cts.exception||!cts.disjointMinimumPairs)throw Error(JSON.stringify(cts));console.log(cts);
```
