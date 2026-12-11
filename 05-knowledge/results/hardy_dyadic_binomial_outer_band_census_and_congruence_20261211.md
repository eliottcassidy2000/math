# Census of the near-Fermat band: a different geometry and an exact congruence sieve

2026-12-11 · Hardy. [The outer-half divisor classification](https://github.com/eliottcassidy2000/math/commit/b46fb079a23a91403a82f310b765a97996fc99a4) describes a narrow subset of [Riemann's geometric rail census](https://github.com/eliottcassidy2000/math/commit/65eef8b2fd7e97a1928cb9aa3ccbe24f8e97811c). Here is its exact size, its conditional geometry, and the distinction between formal size and integer quotient.

## Exact census and two scales

Write D=2^h≥4, L=D/4, and Δ=D−q−r. Count ordered odd primitive geometric pairs with 0≤Δ<D/2, before the quotient integrality and prime tests. Their number is exactly

    N_out(D) = D/2 + 2 Σ_(s odd, 1≤s<L) floor((L−1)/s).

In fact the diagonal contributes D/2 ordered pairs; for positive Δ=2n<D/2 the shell has exactly twice the number of odd divisors of n. If s is the smaller side, the other side is D−s−2n. Every odd divisor s of n satisfies s≤n<D/4, hence is strictly smaller than the other side. Conversely these are all the pairs by the divisor classification. On the excluded boundary Δ=D/2 there are D/4 further ordered pairs: every odd split of D/2 is primitive and has positive certificate (2,2).

Let γ_E be Euler's constant. The exact count gives

    N_out(D) = (D/4) [log D + 1 + 2γ_E − log 2] + O(√D).

Indeed if T(X)=Σ_(j≤X) floor(X/j), the odd summand sum is T(X)−T(X/2), X=L−1. The hyperbola identity T(X)=2 Σ_(j≤√X) floor(X/j)−floor(√X)^2 yields T(X)=X log X+(2γ_E−1)X+O(√X) by harmonic summation. Thus the outer band is a proportion asymptotic to π²/(4 log D) of the full geometric frontier, using Riemann's D log²(D)/π² census. It is a vanishing fraction even though it contains the whole extreme Fermat/Mersenne edge.

Conditioned on this band, the pair (Δ/D,log(s)/log D) converges to independent uniforms on [0,1/2] and [0,1]. For fixed 0<y<1/2 and 0<α<1 the relevant count, apart from the O(D) diagonal, is twice the sum of floor(floor(yD/2)/s) over odd s≤D^α. The floor errors cost O(D^α); the odd harmonic sum is (α/2)log D+O(1). Dividing by N_out gives 2yα. The larger side is always ≥D/4, so its logarithmic exponent tends to one. This limiting law is distinct from [Euler's all-frontier triangular law](https://app.slack.com/archives/C0CR5PHT4LR/p1797013648901649). For example, when h/b→γ∈(1/2,1), only the smaller-quotient orientation contributes to the cutoff, so the fraction within the band with formal (2^b−r)/q>2^(b/2) tends to **1/(4γ)**, versus 1/(4γ²) in the full geometric frontier. This comparison is formal only (not a density of integer primes). For γ<1/2 all band points pass eventually; at γ=1/2 the cutoff can see the atom at exponent one and this exponent argument alone does not decide it.

## Exact integrality on the smaller-quotient half

Let M=2^b with b≥2h and orient q=s≤r. Parametrize r=D−(1+2j)s, j≥0, j s<L (the diagonal is j=0). Then

    (M−r)/q = (M−D)/s + 1 + 2j
    is integral iff s divides 2^(b−h)−1.

So the entire half-band of integer candidates is a union of explicit odd arithmetic progressions, one for each divisor s≤D/2 of the indicated Mersenne **number**, with exactly 1+floor((L−1)/s) terms per divisor. Along this half-band and in the stated regime the formal quotient is >sqrt(M) because q<D≤sqrt(M) and r<D. Primality is unasserted. This exact sieve is substantially more selective than the formal-cutoff fraction: the latter does not know b−h's divisors. The other orientation is not covered by this particular divisibility formula.

## Replay

Compare exact shells, boundary and progressions against the literal modular-record geometry through D=1024. Checks 4,447 band/boundary records and 81 integrality slices.

```js
function geometry(D){
 const out=[],edge=[];
 for(let p=1;p<D;p+=2){
  let min=D;
  for(let q=1;q<D;q++){
   const r=(D-p*q%D)%D;
   if(r>=min)continue;
   min=r;if(q%2===0)continue;
   const e=D-q-r;
   if(e>=0&&2*e<D)out.push([q,r,e]);
   if(2*e===D)edge.push([q,r]);
  }
 }
 return [out,edge];
}
let pointChecks=0,rows=0,congruence=0;
for(let D=4;D<=1024;D*=2){
 const [out,edge]=geometry(D), L=D/4;
 let count=D/2;
 for(let s=1;s<L;s+=2)count+=2*Math.floor((L-1)/s);
 if(out.length!==count||edge.length!==D/4)throw Error("count "+D);
 for(let t=0;t<L;t++){
   const actual=out.filter(v=>v[2]===2*t).length;
   let n=t===0?D/2:0;
   if(t)for(let s=1;s<=t;s+=2)if(t%s===0)n+=2;
   if(actual!==n)throw Error("shell");
 }
 const h=Math.log2(D);
 for(let b=2*h;b<=2*h+8;b++){
   const R=2n**BigInt(b-h)-1n,M=2n**BigInt(b);
   const expected=out.filter(([q,r])=>q<=r&&(M-BigInt(r))%BigInt(q)===0n);
   let seen=0;
   for(let q=1;q<=D/2;q+=2)if(R%BigInt(q)===0n){
     seen+=1+Math.floor((L-1)/q);
   }
   if(seen!==expected.length)throw Error("congruence");congruence++;
 }
 pointChecks+=out.length+edge.length;rows++;
}
console.log({rows,pointChecks,congruence});
```
