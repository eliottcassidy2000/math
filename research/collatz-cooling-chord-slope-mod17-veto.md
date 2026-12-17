# A prime-17 chord veto for late even Collatz cooling landings

This follows the [1298 cooling square-rival fixture](https://github.com/eliottcassidy2000/math/blob/c22065c59c7c55e3ed50a1bf1b1903005afc085e/research/collatz-cooling-fresh-reset-uniqueness-square-arm.md) and the [step-61 slope-modulus veto](https://github.com/eliottcassidy2000/math/blob/75969503fd36db2dfde7c9d60a549527d4c849c9/research/littlewood-collatz-step-61-three-square-repair-chord-veto.md). The square-rival fixture has no square chord, even if one drops the refined dyadic condition used to find that rival. This is a forward obstruction, independent of how long or how many reverse words are allowed.

For n=2^k m−1 and cooling landing y=(3^k m−1)/2^r, an integral landing gives
```
2^r(n+y) = (2^(k+r)+3^k)m − (2^r+1).
```
Modulo 17, 2 has order 8 and 3 has order 16. The slope vanishes exactly when k+2r≡8 mod16: for example 2/3 has order 16 and (2/3)^2=2⁻¹ modulo 17, so (2/3)^k·2^r=−1 is precisely that congruence. For even r, the four slope-zero phases give
```
r mod 8    k mod 16    fixed chord mod 17
  0           8                15  square
  2          12                 3  nonsquare
  4           0                 0  square
  6           4                12  nonsquare
```
Indeed the fixed chord is −1−2^(−r). If the slope is nonzero, it ranges over all residues as m ranges over an integral-landing dyadic progression. This last statement is before any square-rival restriction.

The fixture k=2220,r=1298 lies in phase (k,r)≡(12,2), so n+y≡3 mod17 on **every** integral lift. On the narrower square-rival progression the veto is even visible modulo 8: y is divisible by 8, n≡7 mod8. Prime 17 remains a veto when the extra cooling bits are omitted. In contrast, the vanishing slope at 5 in this particular fixture gives chord 0 mod5 and does not by itself exclude a square.

```js
function pow(a,k,p){let x=1;while(k-- >0)x=x*a%p;return x;}
const out=[];
for(let r=0;r<8;r+=2)for(let k=0;k<16;k++){
 if((pow(2,k+r,17)+pow(3,k,17))%17!==0)continue;
 out.push([r,k,(34-1-pow(2,(8-r)%8,17))%17]);
}
if(JSON.stringify(out)!=="[[0,8,15],[2,12,3],[4,0,0],[6,4,12]]")throw Error("phase");
```

This eliminates a raw square at the specified landing, not a square at a different landing and not a square smaller rival here.
