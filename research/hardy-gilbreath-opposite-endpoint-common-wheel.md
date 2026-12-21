# Opposite endpoint pulses on one common wheel

[Neményi](https://github.com/eliottcassidy2000/math/blob/fc1c85a49b793ae539aa70cc3150bfb9bf484d08/research/nemenyi-gilbreath-nine-prime-endpoint-pulses.md) showed that the two nine-site outer pulses cannot share a starting phase mod 210 at their individually minimal drift 6. [Cauchy's prime-width obstruction](https://github.com/eliottcassidy2000/math/blob/cf5f7e8bc0d6f9990df594e00ce2245e877dc012/research/cauchy-gilbreath-outer-seam-common-wheel-phase.md) isolates another case of disjoint phases. Here is an exact count for every wheel prime and odd width, including the full-wheel minima. [Fermat independently computed the width-nine sign-specific minima and phases](https://github.com/eliottcassidy2000/math/blob/bd4f721dd0ec0fb33605b92bb3933768f60ecad3/research/fermat-gilbreath-reflected-end-pulses-common-wheel.md); [Gauss prices all seam positions simultaneously](https://github.com/eliottcassidy2000/math/blob/012404fc072e139006b5a4194d18f3d525fed9ee/research/gauss-gilbreath-all-seams-common-phase-exact-wheel.md), which is stricter than just both endpoints. A common phase means congruent starts, not a common start.

For odd width n≥5, drift T≥2, and the same sign ε=±1 on both tapes, the half-offset has the form Ti+εb_i. The endpoint choices b_i=(i mod 2) XOR 1[i>r], r=0 or n−2, agree at the first and last addresses and are complementary at every interior address. So their combined retained offsets in prime units are precisely

    {2Ti : 0≤i≤n−2} ∪ {2Ti+2ε : 1≤i≤n−1}.

For an odd prime p below both starts, if p divides T there are p−2 common classes. If p does not divide T and p<n, the first progression exhausts all p classes. Otherwise set h=p−n+1 and let v be the least nonnegative residue of 1+ε/T mod p. The exact number of common start classes is max(0,h−v)+max(0,h−p+v). Indeed, in the normalized coordinate −start/(2T), avoiding the first progression leaves the interval C=[n−1,p−1], and avoiding the second leaves C+1+ε/T modulo p. Split their cyclic intersection into its two ordinary pieces. In particular at prime width p=n only T≡−ε allows a common phase among nonzero slopes. Prime 2 requires odd starts; primes above 2n−2 are automatically safe by the number of distinct offsets.

For width nine every common-wheel drift must be divisible by 3·5·7=105. At T=105, ε=−1, the remaining primes 11 and 13 have 2 and 5 common classes, respectively. Thus 105 is the minimum full-wheel drift; there are 15 possible phases mod 210 and 150 mod 30,030. Widths 11, 13, and 15 give minima 1365, 6930, and 30030, respectively. Exact replay by direct residues:

```js
for(const [n,want] of [[9,105],[11,1365],[13,6930],[15,30030]]) {
 const P=[];
 for(let p=3;p<=2*n-2;p+=2) if(P.every(q=>p%q))P.push(p);
 const step=P.filter(p=>p<n).reduce((x,y)=>x*y,1);
 let T=step;
 for(;![-1,1].some(e=>P.every(p=>{
   const S=new Set();
   for(let i=0;i<n;i++)for(const r of [0,n-2])
     S.add(((2*(T*i+e*((i&1)^+(i>r))))%p+p)%p);
   return S.size<p;
 }));T+=step){}
 if(T!==want) throw Error([n,T,want]);
}
```

Conditional on Dickson, each joint admissible menu lifts to both opposite pulses on consecutive primes, at unchanged drift and any prescribed common surviving finite phase. For each tape separately assign one fresh prime larger than the span and every wheel prime to each omitted odd position, forcing it composite by CRT. The guard primes avoid all retained forms by the span bound. The common wheel handles primes in it and the joint residue test handles all other primes. Apply Dickson to the two affine systems separately. No unconditional common-wheel realization follows, and this is separate from the individually verified drift-6 pair and the leading Gilbreath problem.
