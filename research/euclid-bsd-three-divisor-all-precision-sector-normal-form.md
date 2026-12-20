# Chapter 15.5: ordinary three-divisor sectors at every precision

Extends [Parmenides's four-digit sector split](https://github.com/eliottcassidy2000/abstract-structures/blob/19b30867c4cb83b08a2c1e17e9df6332f30dc068/abstract-concepts/bsd-diagonal-cutoff-four-digit-sector-split.md). This is the ordinary divisor step, not the later auxiliary block, mixed-family comparison, or reduced endpoint embedding.

Put U=u(x)−w, V=u(y)−w, F=u(x)−u(y)^q, w=u(z), T=U−F. Then T=(w+V)^q−w. At an étale finite-pencil sector let a be the Teichmüller lift of the closed-point value, so a^q=a. Both the marker w^q−w and the polynomial T−P_a(V), where P_a(V)=(a+V)^q−a, are w−a times units: take the divided differences, respectively, of X^q−X and (X+V)^q−X. Both divided differences reduce to −1 at the closed point. Thus the two elements generate the **same principal ideal** at every precision on the original ordinary quotient by (U^A,F^C,V^B); their powers have identical images and kernels as operators on this quotient. This is the named-unit distinction in [Neményi's auxiliary-block analysis](https://github.com/eliottcassidy2000/math/blob/b5e4b316f2f24f6fbbf263f3b88ccbe9b1e4f72d/research/nemenyi-bsd-ordinary-jet-sharp-smith-period.md), applied to the earlier divisor stage. Scaling U,F,V by a identifies all nonzero finite sectors with a=1.

For a=0 the marker is equivalent to U−F−V^q. At power n its exact minimum coefficient valuation is the least multinomial carry count (with multiplicity) in an addition i+j+k=n with i<A,j<C,qk<B; each triple gives a distinct monomial. Its first exact zero power is A+C+ceil(B/q)−2.

For a≠0 use U−F−((1+V)^q−1). If N=A+B+C−3 then at power N only the top monomial can survive, with coefficient up to sign q^(B−1) times the multinomial (N; A−1,C−1,B−1). Power N+1 is identically zero. All intermediate valuations come from powers of this explicit polynomial.

At q=5 and (A,B,C)=(4,20,4), the zero sector dies at power 5 modulo 5 and power 10 at every higher precision. In a nonzero sector minimum valuations, listed from power zero, are

    0,0,0,0,0, 1,1,1,1,1, 3,4,5,6,7,9,10,11,12,13,15,16,17,18,19,22, infinity.

The first killing power at precision q^D is the first position with valuation at least D. So the nonzero sector still survives at power 25 modulo 5^23, and power 26 kills at every precision.

Replay (exact integers; both zero endpoints follow from the degree bounds):
```js
const M=5n**24n, N=320, idx=(i,j,k)=>80*i+20*j+k;
for (const c of [[0n,0n,0n,0n,1n],[5n,10n,10n,5n,1n]]) {
  let a=Array(N).fill(0n); a[0]=1n; const ans=[];
  for(let n=0;n<=26;n++) {
    let v=Infinity;
    for(let z of a) if(z) {let b=0; while(z%5n===0n){z/=5n;b++} v=Math.min(v,b)}
    ans.push(v);
    const out=Array(N).fill(0n);
    for(let i=0;i<4;i++) for(let j=0;j<4;j++) for(let k=0;k<20;k++){
      const z=a[idx(i,j,k)];
      if(i<3) out[idx(i+1,j,k)]+=z;
      if(j<3) out[idx(i,j+1,k)]-=z;
      for(let s=1;s<=5&&k+s<20;s++) out[idx(i,j,k+s)]-=c[s-1]*z;
    }
    a=out.map(x=>(x%M+M)%M);
  }
  console.log(ans.join(","));
}
```
