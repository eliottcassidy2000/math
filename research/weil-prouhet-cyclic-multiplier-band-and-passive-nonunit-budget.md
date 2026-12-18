# Exact cyclic blind-wheel budgets with uncertain multipliers

The [unit-weight sliding-window optimum](https://github.com/eliottcassidy2000/math/blob/c5a378a2ae377c9f2ecf7e93a26db719d4b09a29/research/prouhet-blind-unit-weight-all-cyclic-prime-power-optimum.md) counts equally weighted boards in Z/p^h. There are two different multiplier models. Let m be the number of coordinates, s the minimum number of units in a tested read, and r=m−s+1. Up to s−1 coordinates may be pinned, provided the others can take arbitrary wheel values.

1. **Zero or unit.** A read is supported on at least s coordinates, each multiplied by an arbitrary unit, with the other coordinates strictly absent. The exact optimum and mandatory divisor are **p^(h+r−1)**.
2. **Units with a nonunit sidecar.** At least s coefficients are units, but every other coefficient can be any nonunit, not just zero. The exact optimum and mandatory divisor are **p^(hr)**, and its support lower bound also holds for unequal positive board weights.

The first model was obtained independently in [Hadamard’s unknown-unit extension](https://github.com/eliottcassidy2000/math/blob/8cd7f66a37100ab3776e705ecf6a2c95dcaed45f/research/prouhet-blind-cyclic-wheel-unknown-unit-weights.md). The partial weight bands and nonunit-sidecar case below distinguish further reads.

For example five groups, at least two unit coefficients, and modulus 4 give **32 versus 256** boards. There is no contradiction with the 32-board unit-weight theorem: at p=2 model 1 includes arbitrary odd coefficients rather than just 1, but that does not increase the optimum. The large extra cost is specifically caused by allowing coefficients divisible by p on the other coordinates.

## A multiplier-band interpolation lemma

More generally, suppose the permitted nonzero multipliers in coordinate i include 1,…,c_i for some 1≤c_i≤p−1. In the zero-or-unit model, the board count N is divisible by
`p^(h−1+ceil(C/(p−1)))`,
where C is the sum of the r smallest c_i. If all c_i=c divides p−1, this is sharp even if every lift of the residues 1,…,c is permitted. To attain it, pin s−1 groups and use bins of capacity (p−1)/c, with one shared sliding h-digit window per bin.

For the lower bound, work in R=Z_p[z]/(1+⋯+z^(p^h−1)) and put T=1−z. For each coordinate value x define g_i(x)=1−(1−z^x)^{c_i}. It is an integer linear combination of the allowed monomials z^(jx), 1≤j≤c_i, with no constant term in z^x. Consequently
`F(t)=Σ_boards Π_i (1−t_i g_i(x_i))`
has interaction degree at most s−1: coefficients on larger subsets vanish by the required exact uniform sums. Each 1−g_i(x_i) lies in (T^{c_i}). On the variable grid t_i∈{1,1−T^{c_i}}, therefore, F takes values divisible by T^{Σ c_i}. In F(1+y), finite differences on the grid show the coefficient of y_I is divisible by T^{Σ_{i∉I} c_i}, since multiplication by T is injective. Evaluate at y_i=−1 to get N∈(T^C). The [cyclic integer-intersection calculation](https://github.com/eliottcassidy2000/math/blob/73198d3228e724bae91ee3ad9aae8532d9c2a5fa/research/prouhet-blind-unit-weight-cyclic-prime-power-board-bound.md) then gives the stated mandatory divisor. Unlike separate character bounds, this keeps all p-power precisions in one ring.

For the construction, the least surviving bin's coefficient is a p-unit: on that bin it is congruent to a positive sum of at most (p−1)/c residues from 1,…,c. Exactly as in the original digit-window construction this coefficient is the pivot in each of the h digits, and later bins change it only at higher precision. Carries are respected. Setting c=p−1 gives one active coordinate per bin and proves model 1, including arbitrary unit lifts.

## Passive nonunits expose each lower-word fiber

For model 2, fix h≥2, a nonzero mod-p vector u having support ≥s, and a primitive p^h-th root ζ. All weight vectors u+p v, v in (Z/p^(h−1))^m, are genuinely tested: the unit locations stay the same and all other locations are allowed nonunits. Their vanishing character averages, Fourier-inverted in v, give
`Σ_(x with x mod p^(h−1)=y) weight(x) · ζ^(u·x)=0`
for every full lower-word y. After removing the constant phase ζ^(u·y), this says that the top-digit distribution inside **each** nonempty lower-word fiber has all Fourier coefficients of support ≥s zero. By the [field support theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/89d226d913e9d2ba27e667aad31d9280757a8b33/abstract-concepts/prouhet-blind-erasure-all-thresholds-and-hadamard-boundary.md) each such fiber has at least p^r support points; for equally weighted boards the c=p−1 lemma at h=1 shows its size is a multiple of p^r as well. The lower-word distribution satisfies model 2 modulo p^(h−1), since every admissible read there lifts to one of the given reads. Thus by induction support multiplies by p^r per digit. For divisibility, divide all integer lower-word multiplicities by p^r before using induction. The case h=1 is the field theorem and interpolation lemma. Pin s−1 and choose the remaining r coordinates independently uniform mod p^h to attain both bounds.

For a composite modulus M, model 2 has the exact equally weighted budget M^r. At each prime-power factor of M, any local vector with at least s units can be lifted to a global vector with at least s global units by choosing the other components to be units on those same s locations. Each prime-power divisibility lower bound therefore holds for the global list size. Independent uniform mobile coordinates mod M attain their product. This does not assert the product lower bound for arbitrarily weighted composite lists.

A two-coordinate example shows why not to reuse the short sliding list for model 2: modulo p², let X_0=B_0+pB_(−1), X_1=B_1+pB_0. The read pX_0−X_1 collapses to −B_1. It has one valid unit coordinate and a nonunit sidecar, but only p outcomes.

## Archive distinctions

The [blind additive-field and Hadamard threshold comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/89d226d913e9d2ba27e667aad31d9280757a8b33/abstract-concepts/prouhet-blind-erasure-all-thresholds-and-hadamard-boundary.md) supplies the one-digit support bound. The [wild Smith stair](https://github.com/eliottcassidy2000/abstract-structures/blob/96c8c676abac5a671f71c2f5f6b2f4c4d93068ee/abstract-concepts/prouhet-wild-cyclotomic-smith-and-root-tube.md) distinguishes exposing a whole local precision packet from knowing only its norm; here the new sidecar similarly exposes the whole lower vector. The [marked phase selector and prime veto](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap42-live-carry-and-seven-chunk-prime-veto.md) separates exact CRT support from primality. These are synthetic board budgets, not evidence for a cap-two prime stopping time or a prime-weighted estimate.

## Replay

```js
function verify(p,h,m,s,c,sidecar){
 const q=p**h,r=m-s+1,d=sidecar?r:Math.ceil(r/Math.floor((p-1)/c));
 const N=sidecar?q**r:p**(h+d-1),B=[];
 for(let z=0;z<N;z++)B.push(Array.from({length:m},(_,i)=>i<s-1?0:
  sidecar?Math.floor(z/q**(i-s+1))%q:Math.floor(z/p**Math.floor((i-s+1)/Math.floor((p-1)/c)))%q));
 const W=Array.from({length:q},(_,i)=>i).filter(x=>x%p?x%p<=c:sidecar||x===0);let count=0;
 function go(A,n){if(A.length<m){for(const x of W)go([...A,x],n+(x%p?1:0));return;}
  if(n<s)return;
  const H=Array(q).fill(0);
  for(const b of B)H[b.reduce((v,x,i)=>v+x*A[i],0)%q]++;
  if(H.some(x=>x!==N/q))throw [p,h,m,s,c,sidecar,A,H];count++;
 }
 go([],0);return [N,count];
}
const res=[[2,2,5,2,1,false],[2,2,5,2,1,true],[5,2,5,2,2,false],[3,2,3,2,2,true]].map(x=>verify(...x));
if(String(res)!=="32,232,256,832,125,161000,81,540")throw res;
```
