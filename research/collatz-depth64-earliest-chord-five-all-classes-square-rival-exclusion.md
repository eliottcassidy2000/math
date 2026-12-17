# The first chord in the depth-64 corridor is at step five, on every class

The fourth landing is excluded by the [depth-nine forward screen](./collatz-step-four-chord-sharp-eight-triple-free-ascent.md). The fifth landing is different: **every** depth-64 universally nondescending no-`111` dyadic class contains infinitely many seeds with a square chord at step five. But no such chord in those classes has a fresh smaller **square** rival within 20 reverse shortcuts.

The common first eight symbols are `11011011`, forcing n≡251 mod 256. The step-five prefix `11011` lands at y=(81n+85)/32 and the chord equation is q²=(113n+85)/32. At n=251 the chord value is 889≡1 mod 8, and changing n by 256 changes it by 904, a multiple of 8. If n≡N mod 2^64 is prescribed, it is therefore enough to take
```
q² ≡ (113N+85)/32 (mod 2^59),     q≡±18 (mod 113).
```
The first right-hand side is 1 mod 8, and 32·18²≡85 mod 113. CRT produces infinitely many positive q, and n=(32q²−85)/113 retains exactly the prescribed dyadic address. Earlier chords are impossible in this corridor. For example 2555 reaches 6470 at step five, giving chord 95²; this small example illustrates the forward step, not the full depth-64 promise.

## Bounded second-square exclusion

With this chord, y=(81q²+85)/113. The fresh reverse tape begins even because the actual path entered from an odd predecessor. A tape with L steps, s odd steps, and forward offset D could enter from a square w² only if
```
81·2^L q²−113·3^s w²=113D−85·2^L .
```
Every strictly contracting word through L=20 fails the modular replay below, after dividing each equation by the gcd of its three coefficients. The q read is kept odd mod 4 and ±18 mod 113 where applicable. Equal slope requires L=5,s=4: the only fresh candidate has forward word `11110`, offset 65<85, placing its root above the seed. Expanding words could only be smaller for n<32·3^20; the least depth-64 representative is 27,584,393,904,123, much larger.

```js
const ps=[2,3,5,7,11,13,17,19,23,31,37,43,61,73,97,113];
const tables=ps.map(p=>{const m=p*p;return [p,m,[...new Set(Array.from({length:m},(_,i)=>i*i%m))]]});
const gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);const counts=[];
for(let k=1;k<=20;k++){let tested=0;
 for(let w=0;w<2**(k-1);w++){
  let D=0,s=0;for(let i=0;i<k;i++)if((w>>>i)&1){s++;D=3*D+2**i;}
  if(2**k*81>=32*3**s)continue;
  tested++;
  let A=2**k*81,B=113*3**s,C=113*D-85*2**k;
  const g=gcd(A,gcd(B,C));A/=g;B/=g;C/=g;
  const pass=tables.every(([p,m,T])=>{
   const S=new Uint8Array(m);
   for(let q=0;q<m;q++){
    if(p===2&&q%2===0)continue;
    if(p===113&&![18,95].includes(q%p))continue;
    S[A*q*q%m]=1;
   }
   return T.some(x=>S[((B*x+C)%m+m)%m]);
  });
  if(pass)throw Error(JSON.stringify([k,w,A,B,C]));
 }
 counts.push(tested);
}
if(counts.at(-1)!==16664)throw Error(JSON.stringify(counts));
console.log(counts);
```
This exhausts the first live forward chord at the stated reverse budget. It does not exclude later chord landings.
