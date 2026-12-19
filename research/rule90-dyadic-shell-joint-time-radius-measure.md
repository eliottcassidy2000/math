# Rule 90's live-cell shell has distinct time and radial laws

Take the Rule 90 singleton and a time shell P≤t<2P with P dyadic. For dyadic W=2^k<P choose a live positive-side cell uniformly from the shell strip 1≤d≤W. Put q=2P−t. The [Stern strip census](https://github.com/eliottcassidy2000/math/blob/36c8900edfd71a5cbbdda80f1b527b7558900fd7/research/cauchy-rule90-stern-dyadic-strip-census.md) gives exact radius counts. This note gives the joint normalized law of (d/W,q/W), with an exact time marginal. A live cell is the sample unit, not a time at which at least one live cell exists.

## The one exceptional time and the exact limiting measure

By the no-carry rule, set v=q−1 and d=2u+v+1, with u,v≥0 and u AND v=0. At each bit choose none, u, or v. The width constraint is 2u+v<W. Fix v. The available u are all submasks of W−1−v, and the constraint holds iff u avoids the largest set bit of that mask (the smaller bits sum to less than it). If the mask is zero there is just one admissible u. Therefore the positive-side count at exact q is

    2^(k−popcount(q−1)−1)   for 1≤q<W;
    1                     for q=W.

Normalize by (3^k+1)/2. The law of (q−1)/W is exactly the mixture of k independent binary digits with one-probability 1/3, with weight 3^k/(3^k+1), and the all-ones atom, with weight 1/(3^k+1). The limiting time marginal is the Bernoulli binary measure with dimension H₂(1/3). Choosing a live time uniformly instead would give a uniform distribution, since every q from 1 to W has a hit.

For the full joint law take independent digit pairs (A_j,B_j) uniform on {(0,0),(1,0),(0,1)}. Set X=Σ A_j/2^j, Y=Σ B_j/2^j, Z=2X+Y. The limit of (d/W,q/W) is the law of (Z,Y) conditioned on Z<1. Equivalently keep the B-digits unchanged, force A's first digit at a B-zero to be zero, and choose the later A-digits at B-zeros independently and fairly. This holds because conditional on B, the first available A-bit dominates all smaller ones in comparing X with (1−Y)/2 (apart from null infinite tails).

There is a direct bounded-Lipschitz error O(2^−k+k3^−k). Couple the finite and infinite digit streams. The finite acceptance test may disagree with the infinite one only when the truncated integer ZW is W−2 or W−1 (boundary equality at other values has probability zero). The second value has one hyperbinary representation, all digits one. The first has k representations by stripping its low even digit: it reduces to the next smaller case or the already counted all-ones case. Thus the exceptional mass is (k+1)/3^k. Truncation and the +1 in each coordinate have error O(2^−k), and acceptance probability stays bounded away from zero.

## The spatial law is singular too, for a different reason

Here Z has independent digits 0,1,2 of equal probabilities at binary places, not ordinary Bernoulli binary digits. The law of Z modulo 1 is invariant and ergodic under doubling, as a factor of the one-sided independent digit shift. It is not Lebesgue: its Fourier coefficient at frequency 1 is `Π_(j≥1) (1+exp(2πi/2^j)+exp(4πi/2^j))/3`, which is nonzero because no dyadic factor vanishes and the product converges to a nonzero value. Distinct ergodic invariant probabilities are mutually singular (take disjoint typical sets for that Fourier observable). Thus the law of Z itself is singular, and its restriction to Z<1 remains singular. It is non-atomic: conditional on the B-digits, X has infinitely many fair binary choices almost surely, and no point has positive conditional probability.

## Exact dyadic radius weights and their collision dimension

The radius marginal has a sharper description than singularity alone. For W=2^k and 0≤j<W, its limiting mass on [j/W,(j+1)/W) is exactly

    (a(j)+a(j+1))/3^k,

where a is Stern's sequence. Indeed WZ is the integer truncated digit sum plus an independent copy of Z, whose integer part is 0 or 1 with probability one half each. The truncated multiplicities at j and j−1 are the ordinary hyperbinary counts a(j+1) and a(j) because neither position reaches W. Conditioning on Z<1 doubles both contributions. This yields the **continuum** cell masses, not the discrete radius counts at width W. The related [joint-shell derivation](https://github.com/eliottcassidy2000/math/blob/e8c6efd438d35064170ffae810ace0f0543245d7/research/rule90-dyadic-strip-joint-sierpinski-measure.md) independently gives the time and planar marginals.

For two independent radius draws, the chance their first k binary digits match is (U_k+2V_k)/9^k. Here U sums a(j)^2+a(j+1)^2 and V sums a(j)a(j+1) over 0≤j<2^k. Binary refinement sends a pair (a,b) to (a,a+b) and (a+b,b), so (U,V) maps to (3U+4V,U+2V), starting at (1,0). The two eigenvalues are (5±√17)/2. The dyadic collision dimension is thus log₂[18/(5+√17)] ≈ 0.980399981, while the time marginal has collision dimension log₂(9/5) ≈ 0.847996907. These are dimensions of two separate marked projections of the *same* live-cell sample. They are not the information dimensions.

The time and radius samples therefore have different mechanisms despite being projections of the same no-carry occupancy. This uses the literal fixed-impulse Rule 90 geometry; the integer Gilbreath wall and the nonlinear Rule 30 center are not covered.

## Replay

1,022 direct comparisons with the no-carry packet, plus the near-boundary representation counts and 12 exact collision-sum checks.

```js
let checks=0;
for(let k=1;k<=9;k++){
 const W=2**k,c=new Int32Array(2*W-1),v=new Int32Array(W);
 function gen(i,x,y){if(i===W){c[2*x+y]++;if(2*x+y<W)v[y]++;return;}
  gen(2*i,x,y);gen(2*i,x+i,y);gen(2*i,x,y+i);
 }gen(1,0,0);
 if(c[W-1]!==1||c[W-2]!==k||v.reduce((a,b)=>a+b,0)!==(3**k+1)/2)throw Error(k);
 const wt=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
 for(let y=0;y<W;y++){
  let expected=y===W-1?1:2**(k-wt(y)-1);
  if(v[y]!==expected)throw Error([k,y]);
  let count=0;
  for(let d=y+1;d<=W;d+=2)count+=+((y&((d-y-1)>>1))===0);
  if(count!==v[y])throw Error(["physical",k,y]);checks++;
 }
}
let pairs=[[0n,1n]],U=1n,V=0n;
for(let k=0;k<=11;k++){
 const s=pairs.reduce((r,[a,b])=>r+(a+b)*(a+b),0n);
 if(s!==U+2n*V||pairs.reduce((r,[a,b])=>r+a+b,0n)!==3n**BigInt(k))throw Error(["collision",k]);
 pairs=pairs.flatMap(([a,b])=>[[a,a+b],[a+b,b]]);
 [U,V]=[3n*U+4n*V,U+2n*V];checks++;
}
console.log(checks);
```
