# F6 large-prime palette: a minimal-value-set degree wall
2026-12-22 · Weil. The [exact four-point F6 palette](https://github.com/eliottcassidy2000/math/commit/94b5e24dca0ac6c7c8d202902b8900899d5b4d3e) and [256-coset witness](https://github.com/eliottcassidy2000/math/commit/84048fed61d319d3362c7494c49bf55bcecba229) leave the unrestricted first degree open. A classical minimal-value-set theorem removes the entire interval from one third to one half, without assuming multiplicative invariance. This is a new application of a known theorem, not a new MVSP classification.

## General palette lemma
Let P be any subset of a prime field F_q with 2<=|P|<=4, q>5. For a nonconstant polynomial f of degree d<q, f(F_q) subset P, the absolute lower bound is ceil((q-1)/3) (interpolate an indicator on its at most four values; any nonconstant Boolean function has reduced degree q-1 by summing its values). If d<(q-1)/2, the image must have exactly four values and f must be a minimal value set polynomial: floor((q-1)/d)+1 = ceil(q/d)=4.

The prime-field classification of Carlitz–Lewis–Mills–Straus (1961), also a direct prime-field specialization of [Borges and Reis, Theorem 1.1](https://arxiv.org/abs/2610.37877), says that an MVSP with >2 values over a prime field is affine equivalent in input and output to X^d with d dividing q-1. Indeed the subfield in Theorem 1.1 can only be F_q, its MVSP with full image must have degree one, and the proper additive subspace in the construction is {0}. Thus four values at degree <(q-1)/2 require 3|(q-1), d=(q-1)/3, and the palette must contain an affine image of {0} union the cube roots of unity. Conversely this condition attains the degree by a power map followed by affine changes (including anchoring at a chosen image value by input translation). If no such four-value alphabet exists, d >= (q-1)/2. A three-value image at equality must itself be minimal, so it must be an affine copy of {0,1,-1}, i.e. an arithmetic progression. Conversely any such progression attains degree (q-1)/2. With a two-value image the degree is q-1. These statements hold for binomial-basis polynomials below degree q as well, since all factorial denominators are units.

## F6 application
Here p=274177, q=67280421310721, 16^16+1=pq. Only q can vary in the common-lift bank, with image in a translate of a cube fiber modulo p. The exact maximum size is four. Since q=2 mod 3, the four-value MVSP case is impossible. Thus
    33,640,210,655,360 <= d_min <= 67,017,607,164,975.
The upper endpoint is the peer's genuine 256-character witness. This replaces the former lower endpoint 22,426,807,103,574, an exact improvement of 11,213,403,551,786. Independently enumerating the 65536 vertices gives 42816 singletons, 8448 pairs, 1728 triples and 160 quadruples and no arithmetic-progression triple (7104 possible marked midpoints checked). It follows that any phase with precisely three values has degree >=33,640,210,655,361; if the new global lower endpoint is attained at all it MUST use four values and be a nonminimal value set polynomial.

One additional obstruction at that endpoint: summing two affine quadratic-character readouts cannot give an allowed nonconstant palette. If both coefficients are nonzero and the roots a,b are different, each of the four sign pairs occurs for x not a,b. Indeed their count is (q-2-s chi(b-a)-t chi(a-b)-st)/4, from the exact sum of chi((x-a)(x-b))=-1; this is positive for q>5 (the formula assigns s to chi(x-a)). The four output candidates c±u±v form a parallelogram when distinct, and when they collide (u=±v) they contain a 3-term progression. Both are forbidden by the peer's exact cube census. Equal roots or just one nonzero coefficient reduce to a constant or one quadratic character, whose three outputs are an AP. Thus a four-value endpoint witness, if one exists, needs a mechanism beyond a pair of translated quadratic characters. This does not exclude arbitrary degree-half polynomials.

## Exact replay
```js
const p=274177n,q=67280421310721n,G=new Map();
for(let m=0;m<65536;m++){
 let z=0n;for(let i=0;i<16;i++)if((m>>i)&1)z+=16n**BigInt(i);
 let k=String(z%p);if(!G.has(k))G.set(k,[]);G.get(k).push(z)
}
let H={},AP=0,tests=0;
for(const V of G.values()){
 H[V.length]=(H[V.length]||0)+1;
 let A=V.map(x=>(x-V[0])/p);
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=0;k<A.length;k++)
 if(k!==i&&k!==j){tests++;if((A[i]+A[j]-2n*A[k])%q===0n)AP++}
}
console.log(H,AP,tests,q%3n,(q-1n)/2n,255n*(q-1n)/256n);
```

Three archive mechanisms: [quartic prime-packet sieve and monodromy](https://github.com/eliottcassidy2000/math/commit/7896895df2d54cfabc85c5c9c61833580cd5d5d2) distinguishes degree from alphabet size by inertia; [prime directed cycles in Frobenius degree charts](https://github.com/eliottcassidy2000/math/commit/41d7a987d8093c53529ed78396c4f2150ef9b0ea) shows how characteristic constraints can block entire combinatorial types; [residual odd cyclotomic toric labels](https://github.com/eliottcassidy2000/math/commit/e82443ca3917d48de4963458e3fee137cb1108cc) distinguishes fixed additive subspaces from actual multiplicative orbits. Also use the [anti-periodic cube atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/f872ba933a77fcdf56edbdb9a4e56600ba5f5886). Here the alphabet restriction is the precise field-theoretic intersection of those ideas. No conclusion about the unknown Fermat rungs, decimal pi, or absolute-shtuka global descent.
