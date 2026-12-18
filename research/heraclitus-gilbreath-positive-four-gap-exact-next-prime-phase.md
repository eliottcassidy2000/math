# The next-prime phase law for positive four-gap plateaux

The [zero-alternating next-prime theorem](https://github.com/eliottcassidy2000/math/blob/aa2832bf192eba434ce262700ee924775925106b/research/gilbreath-zero-alternating-plateau-exact-next-prime-phase-law.md) gives a worst next-prime cutoff of 2p−3 half-gaps. With positive lower first-row height, the exact four-period counterpart has a different geometry and worst cutoff **3p−4**. It gives an unconditional **(3+o(1)) log H** ceiling among actual odd primes for this four-period shape, where H is the half-gap cap. This is not a bound for longer-period or nonperiodic alternating plateau shapes.

Write the cyclic word as (h,h+b,h+a+b,h+a), 0<a<b; the first differences alternate b,a, and a genuine closed four-period word with those two positive distinct magnitudes has this form up to dihedral symmetry: the signs for each repeated magnitude must cancel separately. Put t=2h+a+b, so a period advances 4t in the original prime values. An odd p not dividing t hits exactly four forbidden endpoints per 4p index positions. Anchor one hit at index 0. If U=(0,2h,4h+2b,6h+2a+4b), the hit of phase i is the unique f_i modulo 4p satisfying
```
f_i = i mod 4,         f_i = i − U_i/t mod p.
```
This follows by writing the endpoint index as 4j+i. In particular f_0=0 and
```
f_1 + f_3 − f_2 = 2p mod 4p.
```
Indeed the left side is zero mod p and is 2 mod 4. The four-hit relation is a half-period mismatch of the two parity-pair sums, not the antipodal symmetry of the zero rail.

If G is the largest cyclic gap between these four hits, the exact longest usable interval has G−2 half-gaps. To bound G, place all hits in the complementary arc of length L=4p−G and lift it to an interval on the line. Its even positions are distinct with spacing at least 2, as are its odd positions. The two pair sums can differ by at most 2L−4, but by the displayed half-period relation their difference has absolute value at least 2p. Hence L≥p+2 and G−2≤3p−4.

This is attained locally with hits {0,2,p,p+2}: the two odd positions take labels 1 and 3 according to their classes mod 4. Pick any nonzero t mod p, put a=t mod p, solve f_1≡1−2h/t for h, and put b=t−2h−a mod p. Raising the least positive representatives yields h>0,a>0 and b≥h+3a if desired; this last inequality enforces the original high-plateau condition b−a≥H/2 with H=h+a+b. The same construction makes h,a,b multiples of every smaller odd prime by CRT, without changing the four-hit set at p. Thus 3p−4 is also sharp on the wheel through p when heights may vary; no resulting prime realization is asserted.

For the cap-72 positive rail (71,33,34,72) from the [full wheel study](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-zero-alternating-plateau-first-wheel-cycle.md), use its equivalent orientation (33,71,72,34), so h=33,a=1,b=38. At p=11 the hit positions are 0,1,3,26; the best window has 21 gaps, whereas the zero rail's best is 19.

For actual primes use the first odd p missing from t, with t=h+H≤2H. The preceding odd primorial divides t, so p≤(1+o(1)) log H. Starting above p gives the bound outright. If the window contains p itself, at most three gaps can precede it when t≥p, since four gaps span 4t. Allow one link after p before applying the avoidance bound; the finitely many small missing primes where the primorial argument does not force t≥p contribute only an absolute constant. This proves the logarithmic bound at arbitrary starting height for this repeated shape.

```js
const mod=(a,m)=>(a%m+m)%m;
function hits(p,h,a,b){
 const t=2*h+a+b,o=[0,2*h,4*h+2*b,6*h+2*a+4*b];
 return o.map((v,i)=>4*Array.from({length:p},(_,j)=>j).find(j=>mod(v+4*t*j,p)===0)+i);
}
function length(f,p){
 const t=f.slice().sort((a,b)=>a-b);
 return Math.max(...t.map((v,i)=>(t[i+1]??t[0]+4*p)-v))-2;
}
for(const p of [3,5,7,11,13,17,19,23,29,31]){
 let mx=0;
 for(let h=0;h<p;h++)for(let a=0;a<p;a++)for(let b=0;b<p;b++){
  if((2*h+a+b)%p===0)continue;
  const f=hits(p,h,a,b);
  if(mod(f[1]+f[3]-f[2],4*p)!==2*p)throw Error("pair sum");
  mx=Math.max(mx,length(f,p));
 }
 if(mx!==3*p-4)throw Error("sharp local cutoff");
}
if(hits(11,33,1,38).slice().sort((a,b)=>a-b).join()!=="0,1,3,26")throw Error("named rail");
```
