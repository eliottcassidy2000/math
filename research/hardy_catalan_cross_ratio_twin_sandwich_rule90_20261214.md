# The Catalan cross-ratio on two twin-prime sandwiches

**Scope:** Exact projective rigidity, local sieve, binary convolution, and a split 2-torsion/nontrivial halving comparison. No twin-prime infinitude, all-depth Gilbreath, tournament theorem, or absolute shtuka claim.

Start with the [dyadic Catalan gate](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/dyadic_twin_gate_catalan_moore_20261205/README.md), [twin-sandwich 2/4/6/8 simplex](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md), [odd-square chart](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/odd_square_20260921_edges.md), [physical four-tournament stencil](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/four_vertex_prime_stencil_and_signed_cycle_20261209/README.md), and [finite Artin return control](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/gestalten_absolute_artin_shtuka_first_sector_20261208.md). These separate integer addresses, topological configuration, and finite comparison data.

## The microcosm and macrocosm have the same projective shape

For ordered x₁<x₂<x₃<x₄ use
`λ=((x₃−x₁)(x₄−x₂))/((x₄−x₁)(x₃−x₂))`.
The microcosm (1,3,7,9) and the prime quartet (101,103,107,109) are translates. Their opposite-pair totals are 10 and 210, respectively, and their cross-ratio is **36/32 = 9/8**. Their twin-pair centers are 2,8 and 102,108. On the small configuration, the missing centers 4 and 6 have genuine twin pairs (3,5) and (5,7). The pin at 5 joins two exceptional small sandwiches without treating the unit 1 or square 9 as prime.

More generally, x=(m−s,m−r,m+r,m+s), 0<r<s integers, gives λ=(s+r)²/(4sr)=1+(s−r)²/(4sr). If the *reduced* numerator and denominator are consecutive proper powers, [Mihăilescu’s theorem](https://doi.org/10.1515/crll.2004.048) forces λ=9/8. Then (s−2r)(2s−r)=0, so s=2r. Conversely s=2r always gives 9/8. This is uniqueness of a shape under the power condition, not a proof of Catalan. The difference between the reduced entries is exactly 3²−2³=1. The coordinate [9:8] gives ∞ mod 8, 0 mod 9, the mixed pair [9:8] mod 10 (∞ mod 2, 3 mod 5), and 8 mod 11. The actual four labels mod 10 are preserved by translation by 100; the cross-ratio is preserved in characteristic zero without any modulus.

## What the sieve really propagates

Outside (3,5), every twin-prime midpoint is a multiple of 6 because parity makes it even and one flank otherwise hits 0 mod 3. For simultaneous twin midpoints m−3,m+3 (four flanks m±2,m±4), the ordinary condition is m≡3 mod 6. The four offsets hit all four nonzero mod-5 classes, so m≡0 mod 5 unless an actual flank is 5. For positive odd m≥5 the exceptional all-prime quartet has m=9: the only candidate centers that contain a 5 are 7 and 9, and 7 contains 3 and 9. All other prime quartets have **m≡15 mod 30**. The first are 15,105,195,825; admissibility does not guarantee a prime quartet (m=45 has 49). For even twin centers 6k, a square cannot be the lower flank (an odd square is not −1 mod 6). The square-blocked upper centers are exactly u²−1 with u≥5 odd and 3∤u. In particular 24 divides every such center. The first three are 24,48,120 with other flank 23,47,119 (11² gives a square upper flank but 119 is already composite). None can be a proper power: Catalan would force the center 8, not divisible by 6.

The odd-square chart on (m−d,m+d), m odd and d=2 or 4, gives the primitive right triangle (m²−d²,2md,m²+d²) when gcd(m,d)=1. At m=5 it gives (21,20,29) and (9,40,41), using the exact chart but not asserting these are both legal signed Collatz edges. The factor-2 scale between the radii survives; the triangle heights do not survive translation.

## One stencil, two spectra

Set the common spacing to 2 and shift exponents so they are nonnegative. The footprint is
`P(X)=1+X²+X⁶+X⁸=(1+X²)(1+X⁶)`.
Over F₂ it is `(1+X)^4(1+X+X²)^2=(1+X)^8+X²(1+X)^4`. Thus in one-sided coordinates this is an exact superposition of two Rule-90/Pascal slices (orders 8 and 4, the second shifted by 2), not an equality of integer absolute differences. On a cyclic tape of length n, its binary nullity is the degree of gcd(P,Xⁿ−1), namely
`min(4,2^v₂(n))+2·[3|n]·min(2,2^v₂(n))`.
The real centered multiplier is `4 cos(t) cos(3t)`: shared zeros give a double zero, and the other zeros occur at primitive twelfth roots. The corresponding real nullity is `2·[4|n]+4·[12|n]`. At widths 8,9,10,11 the binary ranks are **4,6,8,10**, and the real ranks are **6,9,10,11**. This is an actual discrete/continuous spectral comparison of the same operator. It does not identify the tournament adjacency with a cellular automaton.

## Where the tournament rotation can and cannot descend

The four marked branches have Legendre model E: y²=x(x−1)(x−9/8). The choice of which branch is marked ∞ makes the four labels E[2]. At every p≠2,3 the Legendre model is smooth and the four points are rational, so Frobenius is the identity there. By comparison the [archived rational orbit](https://github.com/eliottcassidy2000/math/blob/76d030fe6527951eab7d4c137a980e9ac40e7ab5/05-knowledge/results/cubic_filter_rooted_tournament_prime_sandwich_20261209.md) cycles −1→−7→5→−1 under (z²−29)/4 and fixes ∞. A bijection gives the same four-label carrier and the same source-plus-cycle tournament if one transports that orientation, but the 3-cycle cannot be the Frobenius of the marked split cover. Even the elliptic j-invariants differ: the quartet has 4·73³/81 while the area-six curve attached to the archive has 1728. Equality reduces at the good primes 5,7,17, by the factorization of j(λ)−1728 proportional to ((λ+1)(λ−2)(2λ−1))²; mod 11 the j-values are 2 and 1.

There is a small nontrivial finite-place lift. Halves of T=(0,0) have x=±√λ and y=±i x(x−1), using the duplication numerator (x²−λ)². The four halves therefore generate **Q(i,√2)**: sqrt(9/8)=3√2/4. At odd good p the Frobenius signs on (i,√2) for p≡1,3,5,7 mod 8 are respectively (++),(−−),(+−),(−+). These are the two quadratic characters, not arbitrary signs selected independently at each prime. Fixing i and √2 names the four lifts and the common Galois action is the Klein four group; none of these returns can be the tournament 3-cycle. This distinguishes the named primes 2, 3, and 11: 2 is the non-étale prime for [2], 3 is a collision prime for the Legendre stencil, and 11 is a good prime with both lift signs negative. This is a concrete split/non-split test for the archived finite Artin framework, not a construction of absolute shtukas.

## Finite audit

This checks all prime quartet centers with flanks below 10⁶ and all binary cyclic ranks through 128.

```js
const lim=1e6, p=new Uint8Array(lim).fill(1);p[0]=p[1]=0;
for(let a=2;a*a<lim;a++)if(p[a])for(let b=a*a;b<lim;b+=a)p[b]=0;
let centers=[];
for(let m=5;m+4<lim;m+=2)if([-4,-2,2,4].every(j=>p[m+j])){
 if(m!==9&&m%30!==15)throw Error("wheel");
 centers.push(m);
}
if(centers.length!==166||centers.slice(0,5).join()!=="9,15,105,195,825")throw Error("sieve");
const rank=n=>{
 let basis=new Map();
 for(let i=0;i<n;i++){
  let a=[0,2,6,8].reduce((z,j)=>z^(1n<<BigInt((i+j)%n)),0n);
  while(a){
   let t=a.toString(2).length;if(!basis.has(t)){basis.set(t,a);break;}
   a^=basis.get(t);
  }
 }
 return basis.size;
};
for(let n=1;n<=128;n++){
 const d=n&(-n), nullity=Math.min(4,d)+(n%3===0?2*Math.min(2,d):0);
 if(rank(n)!==n-nullity)throw Error("rank "+n);
}
console.log(centers.length,[8,9,10,11].map(rank));
```
