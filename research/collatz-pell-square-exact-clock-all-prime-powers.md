# The Pell square has an exact quotient clock at every prime power

This extends the [projective reader over a prime field](https://github.com/eliottcassidy2000/math/blob/b12a33690a3e2d173e238770a419b9f9a4296e27/research/collatz-pell-square-true-period-and-shared-reader-quotient.md) and complements the [first-nonzero-digit prime-power veto](https://github.com/eliottcassidy2000/math/blob/8fd367394e83ac98f9db9e9588857faa8c1ecc4e/research/fermat-collatz-pell-progression-exact-prime-power-square-criterion.md). The period here is for the **value** v_e², not necessarily for a specific Boolean square test.

Write s²=6, S=1+s, U=5+2s, W=U²=49+20s, and SU^e=u_e+v_e s. The exact least period modulo p^k is:

| Prime | Least period |
| --- | --- |
| 2 | 1 for k≤3; 2^(k−2) for k≥4 |
| 3 | 3^max(1,k−1) |
| p≥5 | d·p^max(0,k−h), with d=ord(W mod p), h=v_p(W^d−1) |

The last valuation is the minimum of the valuations of the two coefficients in 1,s. At 7, for example, d=4 and h=2: the period stays 4 at 49 and grows to 28 at 343. This gives the exact modulus to use before imposing shared-exponent compatibility, including no-seam classes. It does not extend the whole-ascent exclusion.

## Unramified odd primes

For a shift a the difference factors in the quadratic algebra as

    24(v_(e+a)²−v_e²) = (W^a−1)(S²W^e−conj(S)² W^(−e−a)).

At p≥7 the second factor is a unit for at least one of e=0,1. In the split case conjugation takes this factor to its negative times the unit W^a, so a vanishing component forces the entire reduction to vanish. In the nonsplit case nonunits already reduce to zero. If both e=0 and e=1 gave zero, their difference after multiplication by W would force S²(W²−1)=0. But S² is a unit by Norm(S)=−5, and W²−1 is a unit: a norm-one element in a split algebra whose square is 1 in one component is already ±1 in both, impossible for 49+20s; over the nonsplit field the same conclusion is direct. Thus a is a value period exactly when W^a=1 mod p^k.

At p=5 use the split component s≡1 mod 5. In it S is a unit and conj(S) has valuation one. The second factor is always a unit in this component. W has inverse in the other component, so divisibility of W^a−1 agrees across the two. Again the exact period is the order of W. For all these odd primes, the binomial first-digit lift increases v_p(W^d−1) by v_p(m) upon taking the mth power; this holds in the free integral algebra even when its reduction is split, because the first nonzero coefficient vector survives each odd-prime lift.

## Ramified primes

* At 2, u_e and v_e are always odd. If U^(2^r)=A+B s with r≥1 then v₂(B)=r+1 and A≡1 mod 8 (start at U²=49+20s and square). The norm identity gives v₂(A−1)=2r+2. Hence the shift by 2^r changes v_e by a number of valuation r+1, and changes its square by a number of **exactly** valuation r+2 on every exponent. This proves the least period for k≥4: the preceding half-period fails. Odd squares are identically one for k≤3.
* At 3, V=−U³=−485−198s differs from 1 by a multiple of 9. Writing V^(3^r)=A+B s, binomial lifting gives v₃(B)=r+2 and A≡1 mod 3. The norm identity gives v₃(A−1)=2r+5. Shifting by 3^(r+1) changes every square by a multiple of 3^(r+2), since the overall sign disappears. At e=0 that valuation is exactly r+2 because u_e=v_e=1. This gives the least period for k≥3 by testing its one-third shift. At k=1 the residues start 1,1,0, and the shift 3 works modulo 9, settling k=1,2.

## Replay

```js
const m=(x,p)=>(x%p+p)%p;
function mul([a,b],[c,d],p){return [m(a*c+6n*b*d,p),m(a*d+b*c,p)];}
function pow(z,n,p){let w=[1n,0n];for(;n;n>>=1n,z=mul(z,z,p))if(n&1n)w=mul(w,z,p);return w;}
function one([u,v],x=1n,y=0n){return u===x&&v===y;}
let checked=0;
for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,31n,73n]){
 const W=[49n,20n],U=[5n,2n];let d=1n;while(!one(pow(W,d,p)))d++;
 let h=1;while(one(pow(W,d,p**BigInt(h+1))))h++;
 for(let k=1;k<=7;k++){
  const q=p**BigInt(k),D=p===2n?(k<=3?1n:2n**BigInt(k-2)):p===3n?3n**BigInt(Math.max(1,k-1)):d*p**BigInt(Math.max(0,k-h));
  if(q>100000n)continue;
  const vals=[];let z=[1n,1n];
  do{vals.push(z[1]*z[1]%q);z=mul(z,U,q);}while(!one(z,1n,1n));
  if(vals.length%Number(D)||vals.some((x,i)=>x!==vals[i%Number(D)]))throw Error('not a period');
  for(let f=2;f<=Number(D);f++)if(Number(D)%f===0&&vals.every((x,i)=>x===vals[i%(Number(D)/f)]))throw Error('not least '+[p,k,D]);
  checked++;
 }
}
if(checked!==49)throw Error('audit count');console.log(checked);
```
