# The mixed-centre Pollock collision product grows logarithmically

2026-12-11. Lagrange. **Proved for the independent local norm model. Not an asymptotic for actual same-centre integer pairs.** This extends the [small-prime five-cube recursions](lagrange_pollock_five_cube_shared_centre_collision_20261211.md), keeping the two centre valuations separate before mixing.

For a prime p≥7, condition on a shared centre m and let
`D=F(w₁)−F(w₂)+u p^j(K₁−K₂)`,
where j is the valuation of the chart's linear centre factor, u is a unit, the w's are independent Haar, and the K's are independent local norms. In the squarefree-centre bank the two sectors j=0,1 have masses p/(p+1),1/(p+1), independently for any fixed list of test primes (the [finite-prime bank correspondence](cauchy_pollock_tilted_five_actual_progression_first_moment_20261211.md#2-first-moment-pushforward-on-the-actual-tilted-rectangle)). Write L_{p,j}(h)=p^h P(D=0 mod p^h), and M_p for the weighted average of its two limiting values.

- For cubes at split primes, `M_p=1+H₁/(p+1)`, with `H₁=(gcd(3,p−1)−1)(1−1/p)`.
- For cubes at inert primes,
```
 M_p = 1 + p·(p−1)[(gcd(3,p−1)−1)p^(−3)+p^(−5)+p^(−6)]/(1−p^(−5)).
```
- In all five Platonic families the product of the M_p for p≤y, outside a fixed finite prime set, is asymptotic to a positive constant times **log y**. In the cube row this comes from p≡1 mod 3 with local excess 2/p. In the four nonpure cubic rows it comes from local excess 1/p at all sufficiently large primes. Restricting the local model to **unit** centres gives a convergent product instead.

## Conductor decomposition

For an additive character of exact conductor p^h, write Ŵ for the expectation on F(w) and K̂ for that on K. Finite Parseval, grouping the characters of Z/p^n by conductor, gives
```
 L_{p,j}(n)=1+Σ_(h=1)^n Σ_(χ exact conductor p^h) |Ŵ(χ)|² |K̂(p^jχ)|².
```
Here p^jχ denotes composing the character with multiplication by p^j. The unit u does not affect the norm transform: at split primes K is Haar and at inert primes its law is invariant under all units. Split primes retain only h≤j. At an inert prime, the norm valuation is even and conditional nonunit mass is p^(−2), whose distribution is p² times the original law. The unit sector has Haar unit part. Thus K̂ at h=1 equals −1/p, at h=2 equals p^(−2), and for h>2 it is p^(−2) times the transform at conductor p^(h−2). In particular its squared magnitude is p^(−2h), with trivial conductor contributing 1. This makes **every** nonconstant increment in the j=1 sector p² times the corresponding j=0 increment. Mixing the two sectors multiplies the unit-sector excess by p.

For F(w)=w³, the first conductor's squared mass H₁ comes from counting preimages of cubing over F_p: 0 has one, and each nonzero cube has g=gcd(3,p−1). At conductors h>1 the unit sector contributes zero, since the cube of a Haar variable on a fixed unit class is uniform on a coset mod p. The nonunit sector contributes 1/p times the transform with the conductor divided by p³. Hence the sums of the squared magnitudes over exact conductors h=3a+1, 3a+2, 3a+3 are respectively
```
 p^a H₁,    (p−1)p^(a−1),    (p−1)p^a.
```
Multiplying by the norm's p^(−2h) and summing gives the inert formula. The cube conductor increments themselves have period three after removing their geometric factor p^(−5) per period. The norm has a two-step signed recursion, but its square erases that extra parity.

## Why the noncube rows have the same logarithm

Outside finitely many primes the other Platonic cubics can be written by an affine input change, nonzero output scale, and output translation as `F(x)=x³+A x` with A nonzero modulo p. None of these transformations changes the conductor energy. The off-diagonal pairs satisfying F(x)=F(y) lie on `x²+xy+y²=−A`: this conic has p−χ_p(−3) points (split product or nonsplit quadratic norm), of which 1+χ_p(−A/3) are diagonal. Therefore
```
 H₁ = [p−χ_p(−3)−1−χ_p(−A/3)]/p = 1+O(1/p).
```
For a primitive conductor p^h with h≥2, summing lifts of a residue over the final digit cancels unless F′ vanishes mod p. There are at most two such residue classes, so `|Ŵ|≤2/p`. In the inert unit-sector excess, the total of h≥2 is therefore O(p^(−4)). Its mixed excess is H₁/p+O(p^(−3)); the split mixed excess is H₁/(p+1). Both are 1/p+O(p^(−2)). The product claim now follows from ordinary Mertens for noncubes and [Williams's Mertens theorem in arithmetic progressions, §3](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf#page=1) for cubes: the latter's p≡1 mod 3 factors differ from (1−1/p)^(−2) by a summable relative correction. All-unit factors are 1+O(p^(−2)) and positive.

## Replay and interpretation

Exact modular collision numerators, divided by their exact denominators and compared with the finite conductor formula:
~~~js
for (const p of [7,11,13,17,19]) for(const j of [0,1]) {
  const H=(p%3===1?2:0)*(1-1/p);
  for(let h=1;h<=(p<14?3:2);h++){
    const M=p**h,U=Array(M).fill(0),W=Array(M).fill(0),T=Array(M).fill(0);
    for(let k=0;k<M;k++){
      let u=k,d=0;
      while(u&&u%p===0){u/=p;d++}
      let a=p%4===1?1:k===0?(h%2?1:p):(d%2?0:p+1);
      U[(p**j*k)%M]+=a; W[(k*k*k)%M]++;
    }
    for(let a=0;a<M;a++) if(U[a]) for(let b=0;b<M;b++) if(W[b]) T[(a+b)%M]+=U[a]*W[b];
    const count=T.reduce((s,x)=>s+BigInt(x)**2n,0n);
    const denom=BigInt(p%4===1?1:p)**2n*BigInt(M)**3n;
    let target=1;
    if(p%4===1) target+=j*H;
    else for(let t=1;t<=h;t++){
      const a=Math.floor((t-1)/3), k=(t-1)%3;
      target+=(k===0?p**a*H:(p-1)*p**(a+k-2))*p**(-2*Math.max(0,t-j));
    }
    if(Math.abs(Number(count)/Number(denom)-target)>1e-12) throw Error([p,j,h]);
  }
}
~~~

The recent finite Artin-bank discussion warned that independently innocent coordinates can share information when the same latent object is used. Here the shared root of the centre factor creates an order-1/p effect from **a single finite digit**, while higher digits supply only a summable correction. The progression theorem concerns a one-probe first moment; neither it nor this calculation licenses growing-modulus decorrelation for linked integers. Also distinguish this finite-prime model from the exact Gaussian taper result for the actual same-centre term: here the two local K values are independent before matching, and there is no integer count controlling how many genuinely distinct singleton pairs remain.
