# No smaller square rival at the first possible chord landing through 12 reverses

For the depth-64 no-`111` survivor classes, [the earliest possible raw square chord](https://github.com/eliottcassidy2000/math/blob/8e08c110880f1388633c14b15c1659ecdbbdae7b/research/collatz-first-pre-drop-raw-square-exact-shortcut-four.md) is at the prefix `1101`. This note tests the **two-square** benchmark itself, not only ternary phases new against the unrestricted root bank. The root chord is 2n and is nonsquare for odd n.

Write the chord as v². Then n=(16v²−23)/43 and the landing y=(27v²+23)/43, so v≡±17 mod 43. A fresh rival follows a forward word whose final parity is even. For its length L, odd count s, offset D, a square rival w² would give
```
27·2^L v² − 43·3^s w² = 43D − 23·2^L.
```
Falling strictly below the seed for the depth-64 classes requires contracting slope or equal slope with the favorable carry; the same uniform carry cutoff as in the [length-10 census](./collatz-no-111-first-new-later-ternary-phase-length-ten.md) excludes finite-only expanding slopes. The equal-slope word can only be L=4,s=3, with fresh word `1110`; its offset 19 is smaller than 23 and hence its source is above the seed.

Enumerating all contracting fresh words through length 12 and testing the reduced equations modulo p² for p=2,3,5,7,11,13,17,19,23,31,43,61,73,97 leaves exactly two:
```
L=10: forward 1011111100,   1024 v² − 3483 w² = 4525;
L=12: forward 101111111100, 4096 v² − 31347 w² = 47125.
```
The first is the [previously checked Pell obstruction](https://github.com/eliottcassidy2000/math/blob/2de3159d958297e50acd15b0db98323a0a7ea9e5/research/ramanujan-collatz-first-odd-square-source-conditional-phases.md): its reduced orbits do not satisfy the shared residue requirements. The second has **no integral Pell orbit at all**. Set X=64v, Y=27w, obtaining X²−43Y²=47125. Given a real positive solution unit scale, multiply X+√43Y by a power of the norm-one unit ε=3482+531√43 to bring it into [√(47125/ε),√(47125ε)). This implies |Y|<√(47125ε/172)<1400. Exact square tests of 47125+43Y² for all 0≤Y≤1400 give no squares. The unit need not be fundamental for this obstruction.

```js
const ps=[2,3,5,7,11,13,17,19,23,31,43,61,73,97];
const gd=(a,b)=>b?gd(b,a%b):Math.abs(a);let passes=[];
for(let k=1;k<=12;k++)for(let u=0;u<2**(k-1);u++){
 let C=0,t=0,w="";
 for(let i=0;i<k;i++){const bit=(u>>>i)&1;w+=bit;if(bit){C=3*C+2**i;t++;}}
 if(27*2**k>=16*3**t)continue;
 let A=27*2**k,B=43*3**t,D=43*C-23*2**k;
 const g=gd(A,gd(B,D));A/=g;B/=g;D/=g;
 const ok=ps.every(p=>{const m=p*p,S=new Uint8Array(m);for(let i=0;i<m;i++)S[A*i*i%m]=1;for(let i=0;i<m;i++)if(S[((D+B*i*i)%m+m)%m])return true;return false;});
 if(ok)passes.push([k,w,A,B,D]);
}
if(JSON.stringify(passes)!=='[[10,"1011111100",1024,3483,4525],[12,"101111111100",4096,31347,47125]]')throw Error(JSON.stringify(passes));
for(let y=0;y<=1400;y++){const n=47125+43*y*y,z=Math.floor(Math.sqrt(n));if(z*z===n)throw Error([y,z]);}
console.log(passes);
```
This holds at the first possible chord landing, not every later landing under the two-square benchmark.
