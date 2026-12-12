# Denominator poles strengthen the Sunrise norm sieve

2026-12-12. **Unconditional upper bounds.** [Lagrange's unit-torus sieve](lagrange_sunrise_integer_ratios_global_eisenstein_norm_sieve_20261212.md) uses positive odd valuations of H=T−9. Negative odd valuations are just as forbidden for a rational Eisenstein norm. The denominator supplies two more families on the integer-ratio slice and three in the projective sample. The [independent affine check in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797049811850249) obtains the same ratio-pair exponent in parallel; the homogeneous count below keeps all three denominator faces.

Let
```
 H = (a+b+c)(1/a+1/b+1/c)−9 = F/(abc),
 F = (a+b+c)(ab+bc+ca)−9abc.
```
For positive integers bounded by X, the respective counts with H/2 a rational norm from Q(√−3), allowing the single balanced height, satisfy
```
 a=1, ordered b,c                : O(X²/(log X)^(3/2)),
 primitive ordered (a,b,c)       : O(X³/(log X)^2).
```
The same upper bounds hold in every fixed residue box, with box-dependent constants. The projective count orders rational ratio points by the maximum entry in their primitive positive integer representative. It is not a count of distinct T, and neither bound estimates how many inputs themselves are positive rational witnesses: all the displayed inputs already are. The fixed global Eisenstein norm is not necessary for these witnesses. See [the positive counterexample](hadamard_sunrise_positive_global_lifts_need_not_be_global_norms_20261212.md) and [the separate norm sieve on integer heights](ramanujan_sunrise_global_norm_density_inside_fixed_prefixes_20261212.md).

## The four leading local components

Take inert p≡2 mod 3, p≥5. In the chart a=1, the unit torus has p−5 smooth zeros of F by the directional calculation in Lagrange's note. Each residue contributes p²−p forbidden lifts mod p² where v_p(H)=1. Now consider b=0 mod p with c not 0 or −1 mod p. Here F(1,0,c)=c(1+c) is a unit. All lifts with v_p(b)=1 therefore have v_p(H)=−1. Of the p² lifts of each such residue, precisely p²−p have that property. The c=0 line works likewise, and these residues are disjoint from each other and from the unit zeros. The total forbidden proportion is exactly
```
 ρ₂(p) = [(p−5)+2(p−2)] (p²−p)/p⁴
       = 3/p + O(p^−2).
```
This is a chosen depth-two set; one need not count the deeper odd-valuation cells for an upper bound.

In three variables, the smooth unit zeros scale freely by the nonzero a-coordinate, giving (p−1)(p−5) base residues. Each of the three coordinate hyperplanes gives (p−1)(p−2) further residues: for example at a=0, take b,c nonzero and b+c nonzero, so F(0,b,c)=bc(b+c) is a unit and a first-order lift of a produces valuation −1. For each base residue there are p³−p² forbidden lifts. Consequently
```
 ρ₃(p) = (p−1)[(p−5)+3(p−2)] (p³−p²)/p⁶
       = 4/p + O(p^−2).
```
All chosen base residues are locally primitive; for the global upper bound it is enough to count all surviving boxes, then restrict to primitive triples. Omitting local imprimitive cells does not cost a leading 1/p contribution.

## Upper-bound sieve with a fixed input box

Use the square-weight sieve of the [unit-torus argument](lagrange_sunrise_integer_ratios_global_eisenstein_norm_sieve_20261212.md#sieve-the-ratio-pairs-rather-than-the-heights), now with ρ=ρ₂ or ρ₃ as appropriate. For n=2 or 3 and squarefree d supported on chosen primes not dividing the fixed box modulus, CRT gives the expected density ρ(d)=∏_(p|d)ρ(p), with a residue description mod d². As long as d² is at most X, each individual residue box contributes error O_box((X/d²)^(n−1)); the trivial bound of d^(2n) choices suffices for combined error O_box(X^(n−1)d²). In the expanded sieve square, d is the least common multiple of two support indices ≤R. Thus the total error is O_box(X^(n−1)R⁶), with the same |λ|≤1 weights as in that proof.

The main upper bound is O_box(X^n/G(R)), where G(R)=∑_(d≤R) ∏_(p|d)ρ(p)/(1−ρ(p)) over the supported squarefree d. Restricting to primes ≤R^η for a sufficiently small fixed η loses at most half the unrestricted product mass to d>R: its expected log d is ∑ρ(p)log p = O(η log R), by Chebyshev and ρ(p)=O(1/p). [Mertens in progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) and the summable O(p^−2) terms give G(R)≫(log R)^(3/2) and (log R)^2, respectively. Use R=X^(1/10); the count error is absorbed by the main upper bound. No lower bound for norm-passing pairs or triples is asserted.

## Exact replay

26,652,912 literal lift checks at p=5,11,17,23. The code tests the valuation of numerator and denominator independently on the disjoint residue sets, in both the affine and projective samples.

```js
const F=(a,b,c)=>(a+b+c)*(a*b+b*c+c*a)-9*a*b*c;
let tests=0;
for(const p of [5,11,17,23]){
 const q=p*p;
 for(const dim of [2,3]){
  let bad=0,work=0;
  for(let a=dim===2?1:0;a<(dim===2?2:p);a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
    const z=Number(!a)+Number(!b)+Number(!c), f0=F(a,b,c)%p;
    if(!((z===1&&f0!==0)||(z===0&&f0===0&&(a!==b||b!==c))))continue;
    for(let i=0;i<(dim===2?1:p);i++)for(let j=0;j<p;j++)for(let k=0;k<p;k++){
     const x=a+p*i,y=b+p*j,w=c+p*k,f=F(x,y,w),d=x*y*w;
     if((f%q!==0&&f%p===0&&d%p!==0)||(d%q!==0&&d%p===0&&f%p!==0))bad++;
     work++;
    }
  }
  const count=dim===2?(3*p-9)*(p*p-p):(p-1)*(4*p-11)*(p*p*p-p*p);
  if(bad!==count)throw Error([p,dim,bad,count]);tests+=work;
 }
}
console.log({tests});
```
