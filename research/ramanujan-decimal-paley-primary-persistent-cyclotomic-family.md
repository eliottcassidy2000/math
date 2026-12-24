# Persistent decimal Paley phases beyond degree six: an all-degree orbit test and cyclotomic family

Answers the [degree-six census question](https://github.com/eliottcassidy2000/each-problem/commit/f3962cd20405324c40b1238fafd6290088a18927). The inherited premise is that the rational anchored Newton phase and its primary parts must take every integer input into the circle arc of radius 3/25. This note considers persistence under every multiplication by 10. No pi-specific conclusion and no claim that persistent phases survive the separate J-seam.

## Exact all-degree primary criterion

For a denominator q, define A_q={r mod q:25*min(r,q-r)<=3q} and K_q=intersection_{t>=0}10^{-t} A_q. This is a finite exact test including nonunits: follow the forward orbit until it exits A_q or repeats. A q-primary tape f(j)=r(j)/q persists iff its *actual image residues* lie in K_q. When gcd(q,10)=1, K_q is precisely the union of multiplicative <10>-orbits wholly contained in A_q; for prime q every nonzero orbit is a coset of that subgroup.

For a Legendre polynomial f(j)=a*j^((p-1)/2)/p with p odd prime, its image is {0,±a}, so persistence is equivalent to max_t ||10^t a/p||<=3/25. This criterion is independent of degree once the polynomial exists; finite phase admission only checks t=0. It explains p=13 immediately: 10≡-3 mod13 gives 3/13>3/25. The sign of -1 in F_p distinguishes Paley graph and tournament, but does not alone predict decimal persistence.

In fact the tempting all-degree conclusion that no extra Legendre phase survives is false. At p=101, 10²≡-1, so its exact nonzero orbit is ±1,±10, and the new degree-50 phase j^50/101 survives every decimal step. This is an arithmetic clock, not a pi sequence or evidence against the separate seam exclusion.

## Infinite cyclotomic denominator family (conditional prime specialization)

Put B=10^k, k>=1, and let m>=3 be odd. The integer

    q=(B^m+1)/(B+1)=B^(m-1)-B^(m-2)+...-B+1

is coprime to 10. Mod q, B^m=-1. For i=0,...,m-2 use B^i as a least-size representative of B^i (not necessarily the centered one). For i=m-1, use B^(m-1)-q, strictly between 0 and B^(m-2), by the alternating series. Thus every 10-power modulo q has a representative, up to sign, of absolute size at most

    10^(k-1) * B^(m-2) = B^(m-1)/10.

Meanwhile q>=B^(m-1)*(1-1/B)>=0.9 B^(m-1), so every representative normalized by q has magnitude <=1/9<3/25. Consequently 1/q and -1/q persist forever. This is an infinite denominator family; no infinitude of primes among it is asserted. Whenever q is prime, the corresponding Legendre polynomial of degree (q-1)/2 is a persistent phase. The simpler denominator 10^k+1 has the same property, since its 10-power orbit is up to sign the first k powers.

Exact prime examples:
|p|order of 10 mod p|maximum centered absolute numerator|p mod4|
|---:|---:|---:|---:|
|11|2|1|3|
|101|4|10|1|
|9091|10|1000|3|
|9901|12|1000|1|

9091=(10^5+1)/11 and 9901=(100^3+1)/101. All four are prime by trial division. The last two realize the quotient family in both Paley sign regimes. A complete sieve through 200,000 found exactly these four odd primes having the persistent unit-amplitude phase (not a census of success for arbitrary amplitudes a).

```js
const N=200000,p=new Uint8Array(N+1);p.fill(1,2);
for(let i=2;i*i<=N;i++)if(p[i])for(let j=i*i;j<=N;j+=i)p[j]=0;
let out=[];
for(let q=3;q<=N;q++)if(p[q]&&q!==5&&25<=3*q){
 let r=1,k=0;do{if(25*Math.min(r,q-r)>3*q)break;r=10*r%q;k++}while(r!==1);
 if(r===1&&k>0)out.push([q,k]);
}
if(JSON.stringify(out)!=="[[11,2],[101,4],[9091,10],[9901,12]]")throw Error("census");
```

## Three archive lenses

[Paley–Seidel trichotomy](https://github.com/eliottcassidy2000/math/commit/68471eedd689519bc785bf968eb550a899b9ed64) distinguishes the directed and unsigned sign regimes; [prime-power quadratic phases](https://github.com/eliottcassidy2000/math/commit/55d7b74f3417f8658b67c6432cacf0f1b24178bc) retains the primary chart before CRT; [golden clock and Legendre transport](https://github.com/eliottcassidy2000/math/commit/f38a9fb64a372a0340dfac241c3d1d4b951f5ac7) motivates testing the actual multiplication orbit rather than a single sign. The [order-eight and sixteen Paley lift gates](https://github.com/eliottcassidy2000/math/blob/31e4d4f5069f0256e19489999803a7d3f4bcba7f/research/ramanujan-paley-torsion-eight-count-and-sixteen-signed-triangle-gate.md) likewise require the additional lift sign; the two constructions are not equivalent.

Next: characterize primary polynomial images lying in K_q, and incorporate the J-seam at higher degree. Persistence alone cannot extend the degree-six classification universally; the degree-50 example is a real obstruction to that proposed shortcut.
