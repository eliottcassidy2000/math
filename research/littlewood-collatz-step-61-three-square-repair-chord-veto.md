# One prime rules out a raw-square chord on all three length-15 Collatz repairs at step 61

The [14-class square-rival search](https://github.com/eliottcassidy2000/math/blob/a00b43332b1f51175e0b961ef1632fd08b6ce493/research/fermat-collatz-length-15-square-veto-and-first-length-24-repair.md) finds three classes whose fresh sources can be squares, first via words of lengths 24, 27 and 30 in its search. All three meet at step 61. But at that step **none of the three classes has a raw square chord** (seed plus landing), on *any* lift. This is independent of the choice of rival, its length, or whether it is square. It does not rule out a raw square at a different landing.

Write n=X+2⁶⁴u. The 61-step forward words for these three classes have 39 odds, so their landing is Z+8·3³⁹u for Z=T⁶¹(X). The chord is therefore
```
X+Z + 8(2⁶¹+3³⁹)u.
```
The slope vanishes mod 31: 2⁶¹≡2 and 3³⁹≡−2. All three landings have Z≡8 mod 31, while X has residue 13, 4 or 21, respectively. Hence the chord is constantly 21, 12 or 29 mod 31. All three are quadratic nonresidues. There is no need to solve a separate Pell equation per rival.

## Reusable cutoff test

For a shortcut word of length t with o odd bits and a seed cylinder of width 2^H (H≥t), any prime q dividing 2^t+3^o sees a constant residue of n+T^t(n), no matter which lift is chosen. It can veto a chord even if the alternate square source exists in many CRT classes. This is a test on the forward affine slope and its carry; a test on the rival alone loses that information.

```js
const seeds=[13791270399842975739n,12980778509520601083n,12068975132907929595n];
const remainders=[21n,12n,29n], squares=new Set(Array.from({length:31},(_,i)=>BigInt(i*i%31)));
for(let k=0;k<seeds.length;k++){
  let z=seeds[k], o=0n;
  for(let j=0;j<61;j++){const b=z%2n;o+=b;z=b?(3n*z+1n)/2n:z/2n;}
  const b=(seeds[k]+z)%31n;
  if(o!==39n||z%31n!==8n||(2n**61n+3n**o)%31n!==0n||b!==remainders[k]||squares.has(b))
     throw Error("chord veto");
}
```
