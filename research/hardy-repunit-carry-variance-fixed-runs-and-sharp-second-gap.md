# The quietest carry profile at a fixed run count puts its two long runs opposite

Fix a cyclic binary word with m ones, z zeros, and r runs of each color. In the two-block binary repunit carry model, the variance of the representation weight has the following exact minimum and equality classification:

* There is one one-run of length m−r+1 and one zero-run of length z−r+1; every other run is a singleton.
* The two long runs are as far apart as possible **in the cyclic run order**. Cutting at the long zero-run, the numbers of singleton one-runs on the two sides of the long one-run differ by at most one.
* These are all minimizers up to rotation. If one color has only singleton runs, the relative placement condition is vacuous as a condition on orbits.

Among all m-one residues that are **not** a single cyclic one-run, for m,z≥2, the exact gap above the single-run variance is

    (1−2^(−(m−1)))(1−2^(−(z−1))) / (1+2^(−(m+z))).

Equality has two runs of each color, with lengths (1,m−1) and (1,z−1). In particular the variance gap for putting a one across one boundary tends to one at large counts of both colors. This concerns unconditioned carry variance, not the largest central residue multiplicity or primes.

## Reduce to a strictly convex interaction in the gaps

Put L=m+z, 0<t<1, and let d(a,b)∈{1,…,L−1} be clockwise distance. Write E_t=∑_{a≠b, both ones} t^d(a,b). The weighted cyclic disagreement ∑_{h=1}^{L} t^h D_h differs from −2E_t by a constant determined by m,L. For t=1/2 the [exact carry variance formula](https://github.com/eliottcassidy2000/math/blob/3189d1881e4f246465a69d2bbb92b1971365ec31/research/littlewood-repunit-carry-variance-cyclic-disagreement-spectrum.md) makes its difference at fixed m,z equal to −2ΔE_t/(1+t^L). This extends the [fixed-content extrema](https://github.com/eliottcassidy2000/math/blob/6e66f2257cafcb8f1df2ad19e328cfbc978a2a78/research/hardy-binary-repunit-fixed-content-variance-beatty-farey.md) to a second minimum and a fixed number of runs.

Hold the one-run lengths fixed. The clockwise distances are affine in the zero-run gaps, so E_t is convex on their real simplex. It is strictly convex for r≥2: the distance from the last one before any gap to the first one after it produces the term t^(gap+1), separately for every gap. A maximum is therefore attained only at vertices (all zero gaps of length 1 except one). The same reasoning on the complemented word, whose interaction differs by a fixed constant, forces all but one one-run to be singletons.

## Place the long runs

Start with all zero gaps of length 1 and let the exceptional one-run have length A=m−r+1. Lengthening a chosen zero gap by B=z−r multiplies the directed pair weights that cross it by t^B, leaving the others unchanged. Hence maximize E_t by minimizing the crossing weight P of that gap in the starting circle of length L₀=m+r.

Cut at that gap and put u=1/t. For marked positions x<y in the resulting linear word, the directed path that crosses the gap has weight t^L₀ u^(y−x). Let j,k be the numbers of singleton ones before and after the long one-run, j+k=r−1. Use S_n(v)=∑_(i=0)^(n−1)v^i and F(n)=∑_(i=1)^(n−1)(n−i)u^(2i). Apart from the constant from pairs internal to the long run,

    P/t^L₀ = F(j)+F(k)
      + u² S_A(u)(S_j(u²)+S_k(u²))
      + u^(A+3) S_j(u²)S_k(u²).

Substitute the two geometric sums. For fixed j+k, the coefficient of u^(2j)+u^(2k) is u²(u^A−u)/(u²−1)², positive if A>1. This is minimized exactly at |j−k|≤1. If A=1 or B=0, all placements give the same orbit, as stated. This proof gives the same run-order minimizers for every geometric discount t∈(0,1).

## Sharp second minimum across all run counts

List the m gaps between consecutive ones and let x_i be the number of zeros within each gap. Any non-single-run word satisfies ∑x_i=z and 0≤x_i≤z−1. The convex interaction on this capped simplex is strictly convex (each adjacent-one pair contributes t^(1+x_i)); its maximum must occur at a vertex with nonzero entries z−1 and 1. Thus two zero-runs suffice and are forced. For ones split into lengths a,b and zeros split c,d, the interaction loss compared to moving the c zeros to join d is

    t S_a(t) S_b(t) (1−t^c)(1−t^d).

This follows by summing the two directions of pairs that cross between the one-runs. With a+b=m, c+d=z and all four positive, the product is minimized by the most unequal splits, since (1−t^i)(1−t^(s−i)) increases strictly as i approaches s/2. Insert t=1/2 and the variance conversion factor 2/(1+t^L) for the claimed gap and its equality cases. The convex arguments apply to nonnegative mixtures of such exponential lag kernels as well, provided the mixture is finite on the terms in question and nonzero.

## Exact audit

This checks the fixed-run minimum and every equality case on the 131,038 nonconstant binary words of lengths 2 through 16, using integer-scaled lag sums.

```js
const rcount=(a,L)=>{let r=0;for(let i=0;i<L;i++)if((a>>i&1)&&!(a>>((i+1)%L)&1))r++;return r};
const weight=a=>{let r=0;while(a){r++;a&=a-1}return r};
const val=(a,L)=>{let n=0;const M=(1<<L)-1;for(let h=1;h<L;h++)n+=weight(a^(((a<<h)&M)|(a>>(L-h))))*(1<<(L-h));return n};
let checked=0;
for(let L=2;L<=16;L++){
 const stats=new Map(), make=(m,z,r,j)=>parseInt(Array.from({length:r},(_,i)=>"1".repeat(i===0?m-r+1:1)+"0".repeat(i===j?z-r+1:1)).join(""),2);
 for(let m=1;m<L;m++)for(let r=1;r<=Math.min(m,L-m);r++){
   const reps=new Set();
   for(const j of new Set([Math.floor((r-1)/2),Math.ceil((r-1)/2)])){
     const a=make(m,L-m,r,j),M=(1<<L)-1;
     for(let h=0;h<L;h++)reps.add(((a<<h)&M)|(a>>(L-h)));
   }
   stats.set(m+","+r,[val(reps.values().next().value,L),reps]);
 }
 for(let a=1;a<(1<<L)-1;a++){const [min,A]=stats.get(weight(a)+","+rcount(a,L));const x=val(a,L);if(x<min||(x===min)!==A.has(a))throw Error([L,a,x,min]);checked++}
}
if(checked!==131038)throw Error(checked);
```
