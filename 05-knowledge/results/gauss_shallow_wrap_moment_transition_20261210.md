# The shallow-wrap variance and the rational peak measure

Fix B≥1, take prime q, and sample wrap r uniformly from 1,…,(q−1)/2. Let C be the largest attainable number of cycles. The [isolated Farey tail](https://github.com/eliottcassidy2000/math/commit/518f5ac44052cac843a72a4b4f48cdb1312db7e8) has a moment transition. The mean is of order √(Bq), but
       
    Var(C) = (3B/π²) q log q + O_B(q).

For real p>2 the scale changes to q^(p−1), with the exact constant

    E C^p / q^(p−1) → Λ_B(p)
       = 2 Σ_{b≥1} Σ_{1≤j≤Bb, gcd(j,b)=1} (B/(Bb+j))^p.

For B=1 this is

    Λ_1(p) = ζ(p−1)/ζ(p) − 1 + 2^(−p).

This concerns maximum attainable cycle counts in the matching-layer model, not random counts under randomly sampled matchings.

## The critical second moment

In the earlier Farey count the error before normalization is O_B(H log(2H)+1), where H=√(q/B)/t. The totient sum has the same error and is valid down to H=1. The pointwise count bracket compares the exact maximum with the rational proxy at t±O(1/t+1/√q). Therefore, uniformly for 3≤t≤√(q/B),

    Pr(C≥t√(Bq)) = 3/(π²t²) + O_B(t^(−4) + (H log(2H)+1)/q).

At the upper threshold cutoff the same formula holds as an error bound; outside it the probability is zero. This error includes the O(B/q) probability of deep wraps omitted by the shallow cone. Integrating against 2t gives O_B(1) from the error: after substituting H, the arithmetic contribution is bounded by a constant times the integral of log(2/x) for 0<x≤1. The main term yields (3/π²)log q after rescaling by Bq. Integrating the tail against 1 instead and using any fixed positive lower bracket gives E C of order √(Bq). Its square is O_B(q), proving the variance formula.

## A discrete measure beyond the second moment

By reflection use the full grid 1,…,q−1. For fixed denominator b≥2 and large prime q, the short rational neighborhoods of radius B are disjoint at every fixed bounded denominator. For a reduced fraction a/b each neighboring integer r gives a signed offset j=br−qa, with 1≤|j|≤Bb and gcd(j,b)=1. Conversely each such j chooses exactly one reduced numerator a (since q is a unit mod b) and then its r. For fixed b, the pointwise bracket gives C/q→B/(Bb+|j|), uniformly across these finitely many offsets. The denominator-one boundary rays are the wraps r=1,…,B and their reflections. [Hadamard's deep-wrap formula](https://github.com/eliottcassidy2000/math/tree/7d525edff0a8396436b8ad01692a6a8c06f2997c/05-knowledge/results/hamilton_domino_arbitrary_wrap_balanced_split_spectrum_20261210) gives C/q→B/(B+r), precisely the same formula for b=1.

Consequently the measures q·Law(C/q) converge vaguely on (0,1] to a discrete measure. For every pair (b,j) with 1≤j≤Bb and gcd(j,b)=1, put mass 2 at B/(Bb+j), adding masses where locations coincide. In fact C/q≤1/b for the shortest denominator, so any fixed region bounded away from zero reduces to finitely many denominators. This also explains why prime-grid residues do not affect the atomic limit after averaging.

For convergence of p-th moments above the critical exponent, each b<q accounts for at most 2Bφ(b) wraps; b=q accounts for at most q−1 and contributes O(q^(1−p)) to the weighted sum. The rest above denominator D is bounded by O_B(Σ_{b>D} b^(1−p)), which tends to zero exactly for p>2. This proves the moment limit.

For B=1 regroup t=b+j. At t>2 the allowable b in [t/2,t) coprime to t number φ(t)/2 by reflection b↔t−b. At t=2 there is one rather than half a choice. Thus Λ_1(p)=Σ_{t≥2}φ(t)t^(−p)+2^(−p). The identity φ(n)=nΣ_{d|n}μ(d)/d supplies the stated zeta quotient using absolutely convergent products. The law at p=2 is the logarithmic boundary of this rational-peak phenomenon.

## Replay

The following checks the reduced-offset multiplicities on nine prime grids and the B=1 finite regrouping at three exponents.

```js
const g=(a,b)=>b?g(b,a%b):a;
for(let B of [1,2,5])for(let q of [101,1009,10007]){
 let types=0,mismatches=0;
 for(let b=2;b<=10;b++)for(let a=1;a<b;a++)if(g(a,b)===1){
 const x=q*a/b;
 for(let r=Math.ceil(x-B);r<=Math.floor(x+B);r++){
 const tau=b*r-q*a;
 if(g(Math.abs(tau),b)!==1)mismatches++;
 types++;
 }}
 const predicted=Array.from({length:9},(_,i)=>i+2).reduce((s,b)=>s+2*Array.from({length:B*b},(_,i)=>i+1).filter(t=>g(t,b)===1).length,0);
 if(types!==predicted||mismatches)throw [B,q,types,predicted,mismatches];
}
for(const p of [2.5,3,4]){
 const n=2000;let direct=0, regrouped=0;
 for(let b=1;b<n;b++)for(let j=1;j<=b&&b+j<=n;j++)if(g(b,j)===1)direct+=2/(b+j)**p;
 for(let t=2;t<=n;t++){let phi=0;for(let i=1;i<t;i++)if(g(t,i)===1)phi++;regrouped+=phi/t**p;}
 regrouped+=2**(-p);
 if(Math.abs(direct-regrouped)>1e-12)throw [p,direct,regrouped];
 console.log([p,direct,regrouped]);
}
```
