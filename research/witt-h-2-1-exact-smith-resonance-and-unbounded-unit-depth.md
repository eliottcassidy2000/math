# Three marked Hasse packets (h,2,1): exact Smith form and unbounded unit-depth cost

[Euler's five-read boundary](https://github.com/eliottcassidy2000/math/blob/2c8062587146e23e4f5665d81077c90200d7611a/research/witt-five-read-valuation-tree-sharp-dyadic-repair.md) has a one-bit dyadic resonance. Increasing only the long jet gives an exact formula at every prime and, unlike the five-read model, can require arbitrarily many unit digits. This complements the [many-center Hermite atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/35e3d7b6d8da4eeb12f8ad4ddf9bf33b76faf880/abstract-concepts/witt-many-center-hermite-worst-smith-precision.md), which primarily reads the worst inverse loss.

Over Z_p, keep h consecutive Hasse reads at 0, two at d, and one at c, for distinct centers, h≥2. Write
```
a=v_p(c), b=v_p(d), f=v_p(c−d), rho=v_p(h).
```
The h unit axes are followed by losses J1, J2−J1, J3−J2, where
```
J1 = min(ha, hb, (h−1)b+rho)
J3 = 2hb+ha+2f.
```
If a≥b, J2=2hb. For a<b with b−a≠rho,
```
J2 = min(2hb, hb+(h+1)a, (h−1)b+ha+min(a+rho,b)).
```
The sole resonance is a<b with b−a=rho. In that regime set h0=h/p^rho, u=c/p^a, w=d/p^b. Then
```
J2 = h(a+b) + min(h rho, a, v_p(h0 u−(h+1)w)).
```
At resonance the last valuation is exactly the additional marked-unit information, truncated at C=min(h rho,a). No higher digits can affect this shape. Given the labeled tree and arbitrary uniform compatible unit lifts, the probability of a resonance bonus at least j is 1/((p−1)p^(j−1)) for 1≤j≤C; the final atom includes all higher lifts.

## Proof by low minors, without changing the marked centers

The h first coefficients are unit pivots at zero. The remainder is
```
d^h        d^(h+1)        d^(h+2)
h d^(h−1)  (h+1)d^h       (h+2)d^(h+1)
c^h        c^(h+1)        c^(h+2).
```
The minimum entry valuation gives J1 and the confluent determinant d^(2h)c^h(c−d)² gives J3. If a≥b, all two-minors have valuation at least 2hb, attained by the first two columns of the first two rows.

For a<b, the first two rows attain minimum valuation 2hb. The value rows at d and c attain hb+(h+1)a. The three minors involving the derivative row and the value row at c, up to sign, are
```
d^(h−1)c^h (h c−(h+1)d)
d^(h−1)c^h (h c²−(h+2)d²)
d^h c^(h+1) ((h+1)c−(h+2)d).
```
The last cannot beat hb+(h+1)a. Off resonance the first linear bracket has valuation min(a+rho,b), which is no larger than the lower bound for the quadratic bracket. On resonance rho>0, so (h+1) is a unit. The linear bracket is p^b times h0 u−(h+1)w; in the quadratic bracket h c² has valuation 2a+rho strictly below the other term, even at p=2. Relative to h(a+b), the competing offsets are therefore h rho, a, and the marked-unit valuation, giving the formula.

## A six-read ternary test and an unbounded family

Take h=3, p=3, d=81, and c=351 or 837. Both labeled depth triples have a=f=3 and b=4. Their normalized c-units 13 and 31 agree modulo 9 yet give different losses:
```
351: (0,0,0,9,14,16)
837: (0,0,0,9,15,15).
```
The distinction is the third ternary unit digit. In this example the four bonuses 0,1,2,3 have probabilities 1/2,1/3,1/9,1/18. The tree and determinant cannot identify the right profile.

For any p choose h=p^rho and a≥h rho, b=a+rho. Set w=1, C=h rho, and take u=(h+1)+p^(C−1) or (h+1)+p^C. These are both units, with the same labeled tree and the same unit through C−1 digits, but give bonuses C−1 and C. Thus no fixed-size unit prefix, however long, determines even this three-center family when the long jet can grow. This is a local Hasse precision theorem, not an identification with the original Witt filtration across primes.

## Independent exact replay

```js
const val=(x,p)=>{if(!x)return Infinity;let z=0;while(x%p===0n){x/=p;z++}return z;};
function pred(h,c,d,p){const a=val(c,p),b=val(d,p),f=val(c-d,p),rho=val(BigInt(h),p),j1=Math.min(h*a,h*b,(h-1)*b+rho);
let j2;if(a>=b)j2=2*h*b;else if(b-a!==rho)j2=Math.min(2*h*b,h*b+(h+1)*a,(h-1)*b+h*a+Math.min(a+rho,b));
else{const u=c/(p**BigInt(a)),w=d/(p**BigInt(b)),n=BigInt(h)/(p**BigInt(rho));j2=h*(a+b)+Math.min(h*rho,a,val(n*u-BigInt(h+1)*w,p));}
const j3=2*h*b+h*a+2*f;return [j1,j2-j1,j3-j2];}
const D=(a,b,c,d)=>a*d-b*c;
function exact(h,c,d,p){const H=BigInt(h),A=[[d**H,d**(H+1n),d**(H+2n)],[H*d**(H-1n),(H+1n)*d**H,(H+2n)*d**(H+1n)],[c**H,c**(H+1n),c**(H+2n)]];
let j1=Math.min(...A.flat().map(x=>val(x,p))),j2=Infinity;
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let k=0;k<3;k++)for(let l=k+1;l<3;l++)j2=Math.min(j2,val(D(A[i][k],A[i][l],A[j][k],A[j][l]),p));
const j3=val(A[0][0]*D(A[1][1],A[1][2],A[2][1],A[2][2])-A[0][1]*D(A[1][0],A[1][2],A[2][0],A[2][2])+A[0][2]*D(A[1][0],A[1][1],A[2][0],A[2][1]),p);return [j1,j2-j1,j3-j2];}
let n=0;for(const p of [2n,3n,5n,7n])for(let h=2;h<=20;h++)for(let i=-18;i<=18;i++)for(let j=-18;j<=18;j++)if(i&&j&&i!==j){const c=BigInt(i),d=BigInt(j);if(String(pred(h,c,d,p))!==String(exact(h,c,d,p)))throw Error([p,h,c,d].join());n++;}
const ex=[351n,837n].map(c=>exact(3,c,81n,3n));
if(String(ex)!=="9,14,16,9,15,15")throw Error(String(ex));
if(n!==95760)throw Error('wrong census size');
```

## Archive lenses

- [Ternary endpoint carry pricing](https://github.com/eliottcassidy2000/math/commit/5374f014ddfdc011af898afc291cb170dc0b41cf) lets the low address decide whether a second direction is visible even when the high degree agrees. Here the corresponding low-address condition is the unit ratio at resonance.
- [Perpendicular Mondrian levels](https://github.com/eliottcassidy2000/math/commit/5dda6a525d947af355102022ae1505039b0d7bc0) show how a small persistent mark can govern a long repeated construction. The Hasse cap is calculable and can itself grow with the number of reads.
- [Diagonal-erased Fibonacci seam fibers](https://github.com/eliottcassidy2000/math/commit/8d95e20771bf661453400527fdce62303fe704c2) separate physical matchings from their aggregate parity. The determinant here likewise fails to determine which individual Smith axis receives the extra digit.
