# A single reset deficiency can reject nearly every prime endpoint

Start with [Hardy's sharp amplification family](https://github.com/eliottcassidy2000/math/blob/7447ba507d992b0a1f4d693ecc21b783a8ebb1f0/research/gilbreath-terminal-reset-sharp-hole-amplification.md). Use height cap 1, one deficient rescaled center 1+L, and t≥1 preceding passing centers at the current hull top. Put M=L+2. For an odd terminal input q above an odd center c, use the rescaled coordinate x=(q−c)/2. The upper end of the hull is 2^t M in x.

**The exact five safe classes.** Within that hull the endpoint is safe if and only if
`q ≡ c−4, c−2, c, c+2, or c+4 (mod 4M).`
At t=1 the holes are the consecutive rescaled sites [3,2M−3], by the first outer reflection. At each additional fold the old hull top is a multiple of 2M, and reflection preserves this periodic symmetric rule. Equivalently, safe x are precisely the five classes −2,−1,0,1,2 modulo 2M.

For fixed c,M and t→∞ the proportion of **prime** endpoints in the hull that reset is exactly the number of reduced safe classes divided by φ(4M), asymptotically. This follows from the [prime number theorem in fixed arithmetic progressions](https://kskedlaya.org/ant/chapter-5.html); finitely many primes dividing 4M do not change the limit.

* At L=1, the bad class is q≡c+6 mod 12. For a pinned prime c>3 the bad proportion among prime candidates is 1/4, not the odd-lattice proportion 1/6.
* At c=23, M=285, safe residues are 19,21,23,25,27 modulo 1140. Only 23 is reduced. The bad proportion among prime candidates consequently tends to 287/288. Even the actual next prime after 23, namely 29, is already a bad input for these supplied drivers.
* For any fixed prime c>4, select an odd prime factor of each c±2,c±4 and put their product into M, skipping c. Infinitely many multiples of that product remain coprime to c. The only reduced safe class is then c, so the same construction makes the bad proportion arbitrarily close to one. Limits are taken first at a fixed M as t grows, then along the choices of M.

This is not a sequence of genuine prime-prefix edges. It shows that one deficiency and prime-only endpoint filtering cannot give a positive uniform reset proportion in the supplied-driver model. It does not disprove the prime-prefix suffix inequalities or Gilbreath.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let M of [3,5,10,285])for(let t=1;t<=5;t++){
 const d=[M-1];for(let i=0;i<t;i++)d.unshift(M*2**i);
 for(let x=0;x<=M*2**t;x++){
   let y=x;for(const u of d)y=Math.abs(y-u);
   const a=x%(2*M),good=(a<=2||a>=2*M-2);
   if((Math.abs(2*y-1)===1)!==good)throw Error("periodicity");
 }
}
const safe=[19,21,23,25,27].filter(r=>gcd(r,1140)===1);
if(safe.join()!=="23"||Array.from({length:1140},(_,i)=>i).filter(r=>gcd(r,1140)===1).length!==288)throw Error();
```
