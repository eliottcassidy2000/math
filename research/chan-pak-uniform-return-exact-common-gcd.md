# Exact common divisors of the three uniform-return clocks

For the three [cubic return clocks](https://github.com/eliottcassidy2000/math/blob/4f7b72463ee7b1121e0d88c276f4202d8c9ed320/research/chan-pak-tribonacci-return-projective-root-phases.md), let f_s^(II), f_s^(IP), f_s^(PP) denote the Hamilton counts after removing the common 49, and D_s their gcd. For every s≥2,
```
D_s = 3^a · 13^b,
a = 2 if s≡3 mod 13; 1 if s≡1,6,7 mod 13; 0 otherwise,
b = 1 if s≡32,40 mod 56; 0 otherwise.
```
In particular **D_s divides 117**. The two exponents are exactly independent in natural density: a has probabilities 9/13, 3/13, 1/13 for 0,1,2, and b has probability 1/28 of being one. This is about divisibility shared by all three types, not the frequency of prime cofactors.

## The unimodular companion gives a global gcd cap

Use the cubic companion C(x,y,z)=(y,z,x+y+z). The three seed columns at return length two form the matrix
```
V = [[81281,82467,83673],
     [95481,97335,99225],
     [190337,193995,197721]],
det(V) = −2^6·3^6·13^3.
```
The row of three counts is e₁ C^(s−2)V. The first-row vector e₁C^(s−2) is primitive because det C=1. Multiplying the count row by the adjugate of V shows that D_s divides det(V). Thus the three sequences cannot share any prime other than 2, 3, 13, at *any* return length. Parity of the initial cubic states is odd in all coordinates and stays odd by the recurrence. The mixed and Paley clocks have forced factors 9 and 81; the [ternary certificate](https://github.com/eliottcassidy2000/math/blob/22090fd26ca76b3dfc21e3f65f9eccf93ee10b11/research/euler-chan-pak-uniform-return-ternary-lift-law.md) excludes 27 from the interval clock. A mod-nine walk therefore suffices for the common exponent a.

At 13 there are six common roots in a 168-phase window, exactly the repeated pair 32,40 modulo 56. No phase modulo 2184 survives modulo 169, so the determinant's apparent capacity of three factors of 13 is not attained. The two final phase tests are coprime, giving the density statement directly.

## Exact replay of the last two digits

```js
const V=[[81281,82467,83673],[95481,97335,99225],[190337,193995,197721]];
const det=V[0][0]*(V[1][1]*V[2][2]-V[1][2]*V[2][1])
         -V[0][1]*(V[1][0]*V[2][2]-V[1][2]*V[2][0])
         +V[0][2]*(V[1][0]*V[2][1]-V[1][1]*V[2][0]);
if(det!==-102503232)throw Error("det");
const step=(w,m)=>[w[1],w[2],(w[0]+w[1]+w[2])%m];
const start=i=>V.map(row=>row[i]);
function period(n,m){
 for(let i=0;i<3;i++){
  const v=Array.from({length:3},(_,j)=>Number(i===j));let w=v;
  for(let j=0;j<n;j++)w=step(w,m);
  if(w.join()!==v.join())throw Error("period");
 }
}
period(39,9);period(168,13);period(2184,169);
let x=start(0).map(v=>v%9);
for(let s=2;s<41;s++){
 const a=x[0]%9===0?2:x[0]%3===0?1:0;
 if(a!==(s%13===3?2:[1,6,7].includes(s%13)?1:0))throw Error("3");
 x=step(x,9);
}
for(const [len,m] of [[168,13],[2184,169]]){
 let w=[0,1,2].map(i=>start(i).map(x=>x%m));
 for(let s=2;s<len+2;s++){
  const z=w.every(v=>v[0]===0);
  if(z!==(m===13&&[32,40].includes(s%56)))throw Error("13");
  w=w.map(v=>step(v,m));
 }
}
```

The gcd statement is for the normalized clocks; the unnormalized common path count divisor is exactly 49D_s.
