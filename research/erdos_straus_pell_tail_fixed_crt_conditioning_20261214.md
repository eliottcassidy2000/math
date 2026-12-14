# A fixed prime progression does not change the leading Haar Pell tail

The [two-term Haar-unit tail](https://github.com/eliottcassidy2000/math/blob/c2ce7e86359d3c835c1f275b985b46801a0c3d5d/research/erdos_straus_pell_tail_second_constant_20261214.md) survives **conditioning on any fixed reduced congruence P=r mod L**: the leading coefficient is exactly the unconditional one. This includes conditioning on the first nonordinary double itself (m=4, r=3739 mod 4895). There is also an absolutely convergent marked formula for the conditional second constant. This is for the expected number of nonordinary doubles beyond K under the compatible Haar-unit measure, not an independence theorem, a joint-cutoff asymptotic for primes, or a first-witness result.

## Conditional read

Fix m≥4. For the first nonordinary level write h=ab where a is the scale divisor named by the residue class, B=m²h and q=F(B)=B(B+1)(B+2)−1. The row is Y=(q+1)/m, and the class is R=−ma(B+1)² mod q. By CRT its conditional probability is
```
w_L,r(a,b) / φ(q),
w_L,r(a,b) = φ(l) [R=r mod l],    l=gcd(q,L).
```
In particular 0≤w≤φ(L). The expression depends only on (a,b) mod L. Unlike counting just the row, this read keeps which divisor a was chosen. Compare the [divisor carrier atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/32b5b4ccd9cb88f9f14e892c93902201070d0845/abstract-concepts/divisor-fiber-counts-versus-selected-reads.md).

Let c_D(z) be the constant defined by
```
Σ_(n≤U,n=z mod D) 1/n = (log U+c_D(z))/D + O(1/U)
```
where the error is uniform in D,z by the counting discrepancy ≤1. For each squarefree d put D=lcm(d,L), and let E_d be the residue pairs (a,b) mod D for which d|F(m²ab). Let λ_d=1/φ(d). Then the new second constant is the explicit convergent series
```
J_(L,r) = Σ_(d squarefree) λ_d / D²
          · Σ_((a,b) in E_d) w_L,r(a,b) [c_D(a)+c_D(b)−1].
```
Define C_m=Π_(p∤m)(1+r_p/p²), with r_p the number of roots of F mod p. The conditional mean is
```
1 / (2m^(8/3)K^(2/3)) ·
 [ C_m (log K−5 log m)/3 + J_(L,r) + 3C_m/2 ]
 + O_(m,L,ε)(K^(−4/5+ε)).
```
For L=1 this is the unconditional expansion. The average of J_(L,r) over reduced r gives J_(1,0), but the marked harmonic terms need not cancel class by class.

## Why the leading term forgets the progression

Expand q/φ(q)=Σ_(d|q, squarefree) λ_d. In a fixed residue-product fiber ab=h mod D, apply the permutations (a,b)→(ua,u^(−1)b) for units u mod D. They preserve h and therefore preserve q mod D and l. Because q≡0 mod l, h, m and B+1 are units modulo l. Thus R is a unit modulo l and runs uniformly over those units: the multiplier u mod l ranges over every unit (reduction of the unit group of D onto that of its divisor l). Exactly a 1/φ(l) fraction of the fiber meets any given reduced r. This cancels the CRT factor φ(l). Therefore
```
Σ_((a,b) in E_d) w_L,r(a,b) = |E_d|
```
**for each d separately**, and indeed for each named product fiber. Since |E_d|/D² is unchanged by lifting from d to D, it is r(d)φ(d)/d², where r(d) is the squarefree multiplicative root count. Multiplying by λ_d and summing gives C_m. The harmonic constants depend on the individual residue pairs, so the same permutation proof cannot be applied after attaching them.

## Error control

The divisor hyperbola for a fixed pair of residue classes yields
```
# {(u,v)>0: uv≤T, u=a mod D, v=b mod D}
= T/D² [log T+c_D(a)+c_D(b)−1] + O(√T/D+1).
```
Split the count into the two legs and subtract their overlap square; each one-dimensional count is its interval length divided by D up to error one. Apply this for d≤√T. For each of r(d) root classes of ab mod d, both coordinates are units mod d; there are φ(d) choices for the first residue, and at most L² lifts per pair. The accumulated hyperbola error against λ_d is O_(m,L,ε)(T^(1/2+ε)). For d>√T use w≤φ(L), standard divisor bounds on τ(h), τ(q), and 1/φ(d)≪_ε d^(−1+ε), exactly as in the unconditional expansion.

To extend the main series, note that Σ_(z mod D)|c_D(z)|≪D log(2D). To see this, take representatives 1≤z≤D, isolate D/z in the harmonic sum along z+Dk, and compare subsequent terms with the harmonic series; their difference from it is bounded uniformly in z/D. The conversion from the number of progression terms to U contributes −log D. For each fixed root product mod d, any coordinate mod D is used at most L times, because the other coordinate is unique mod d. Thus each absolute summand of J is O_L(r(d)log(2d)/(d φ(d))), and the excluded tail contributes O_(m,L,ε)(T^(1/2+ε)) after multiplication by T. We have shown that summing w q/φ(q) over ab≤T gives C_m T log T+J_(L,r)T+O_(m,L,ε)(T^(1/2+ε)).

Now set t=(K/m⁵)^(1/3)+O_m(1), replace 1/q by 1/(m⁶h³), and use partial summation. The error from the cubic tier is O_(m,L,ε)(K^(−5/6+ε)); the higher tiers give O_(m,L,ε)(K^(−4/5+ε)) because conditioning increases a cylinder mass by at most φ(L). This proves the expansion.

## Residue balance replay

The integer test checks 1560 combinations (m,L,d,r), including square factors in L. It checks the balance after summing the named pairs, not pointwise equality.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function phi(n){let s=0;for(let a=0;a<n;a++)s+=gcd(a,n)===1;return s;}
function lcm(a,b){return a/gcd(a,b)*b;}
let checks=0;
for(const m of [2,3,4])for(const L of [2,3,4,5,8,11,23,25])for(const d of [1,2,3,5,6,7,10,11]){
 const D=lcm(d,L),U=[];
 for(let r=0;r<L;r++)if(gcd(r,L)===1)U.push(r);
 const tally=new Int32Array(L);let total=0;
 for(let a=0;a<D;a++)for(let b=0;b<D;b++){
  const B=(m*m*(a*b%D))%D,q=B*(B+1)*(B+2)-1;
  if(q%d!==0)continue;
  total++;
  const l=gcd(Math.abs(q),L),R=(-m*a*(B+1)**2)%l;
  for(const r of U)if((r-R)%l===0)tally[r]+=phi(l);
 }
 for(const r of U){if(tally[r]!==total)throw Error(JSON.stringify({m,L,d,r,total,t:tally[r]}));checks++;}
}
console.log({checks});
```
