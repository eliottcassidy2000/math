# The Type II Pell ladder reaches numerators two and three

The archive's [short Type II divisor dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/864734469e83697a24abfcc1cad79ffd298973e0/abstract-concepts/erdos-straus-short-type-ii-fraction-and-crt-banks.md) now has a [sharp upper bound](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md) and a [complete reversed Pell ladder](https://github.com/eliottcassidy2000/math/blob/c5cd1f11f61976690ffe96e958d16a29a2f56cbd/research/erdos_straus_all_double_rows_pell_ladder_erdos_20261214.md) stated for m≥4. Both extend to **every m≥2**, with the same hypotheses on p and K. This is the exact lower endpoint for the divisor collision mechanism: m=1,Y=2 already has a triple fiber modulo Y−1.

## The two places to check

Writing D=mY−1, one has D>Y for Y≥2 and m≥2. The excluded row Y=1 has only a single divisor of Y². The three-divisor argument is unchanged: for u<v in the same class, v−u≥gcd(u,v)D, and uv/gcd(u,v) divides Y². Thus v>D while uD<Y², prohibiting a divisor from occupying both roles.

In the normalized descent put P=αs²<Q=βt², M=mH≥2, and q=(Q−P)/(Mαβst−ε), with ε=±1. The shear gives βtt'=P−εq. Its right side exceeds −βt: in the only nontrivial sign ε=+1, q<βt follows from Mαβst−1≥t and Q−P<Q. The first inequality holds already for M≥2 since 2t−1≥t. So the integral t' is nonnegative. In the other sign, (√(PQ)−P)/q>M√(αβ)P/2≥1, so P+q<√(PQ), exactly what the descent needs. The sign-+ case follows from P−q<P. All termination and recovery arguments are unchanged. The original divisor-to-ratio map and the equality progression p≡−m modulo lcm(mY−1:Y≤K) also work without m≥4. In particular the optimum remains K+floor(K/m). The first nonbase rows are 60 for m=2 and 330 for m=3: the colliding pairs are respectively (25,144) modulo 119 and (100,1089) modulo 989.

## A second term for the nonbase collision count

Let X=(K/m⁵)^(1/3), with m fixed. The first nonbase level contributes exactly the sum of τ(L) over positive integers satisfying mL(1+m²L)(2+m²L)≤K. Its real cutoff is X+O_m(1); moving the cutoff to X costs at most O(√X), since τ(L)≤2√L. The elementary divisor hyperbola estimate is sum_{L≤X}τ(L)=X log X+(2γ−1)X+O(√X). The higher levels contribute O_m(K^(1/5) log²(2K)) by the ladder bound. Consequently the total number of nonbase **residue collisions** through K is
```
X log X + (2γ−1)X + O_m(K^(1/5) log²(2K)).
```
This counts pairs of compatible divisors (equivalently double-witness residues when the prime is sufficiently large), not witnesses in an individual prime row, and does not settle Erdős–Straus.

## Independent audit

Use half-steps on squared coordinates: if P,Q are successive squared Pell coordinates and R is their product times the lead coefficient, advance to (Q,m²L·Q+2R+P,m²L·Q+R). Start from (1,m²L,m²L) and use only odd half-step indices. This checks the sibling two-step implementation using 110,000 independently factored rows.

```js
function ds(Y){
 const out=[1];let n=Y;
 for(let p=2;p<=n;p++)if(n%p===0){
  let e=0;while(n%p===0){n/=p;e++;}
  const old=out.slice();for(let i=1,j=p;i<=2*e;i++,j*=p)for(const d of old)out.push(d*j);
 }return out.sort((a,b)=>a-b);
}
const K=10000;
const counts=[];
for(let m=2;m<=12;m++){
 const expected=new Set(), nonbase=new Set();
 for(let L=1;m*L<=K;L++){
  const N=m*m*L;
  // P_i=X_i^2, R_i=sqrt(N) X_i X_(i+1).
  let P=1,Q=N,R=N;
  const G=[];for(let g=1;g*g<=L;g++)if(L%g===0){G.push(g);if(g*g<L)G.push(L/g);}
  for(let j=1;R<=m*K;j++){
   if(j%2){if(R%m)throw Error("row");for(const g of G){const key=[R/m,g*P,g*Q].join(":");if(expected.has(key))throw Error("duplicate");expected.add(key);if(j>1)nonbase.add(key);}}
   [P,Q,R]=[Q,N*Q+2*R+P,N*Q+R];
  }
 }
 const old=expected.size;
 for(let Y=1;Y<=K;Y++){
  const D=m*Y-1,R=new Map();
  for(const w of ds(Y)){const v=w%D;if(R.has(v)&&!expected.delete([Y,R.get(v),w].join(":")))throw Error([m,Y,R.get(v),w]);R.set(v,w);}
 }
 if(expected.size)throw Error("missing in direct scan");
 counts.push([m,old,nonbase.size]);
}
if(JSON.stringify(counts.slice(0,3))!==JSON.stringify([[2,43391,15],[3,27568,5],[4,19963,3]]))throw Error("unexpected collision census");
```
