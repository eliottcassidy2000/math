# Twelve square offsets are rigid; offset 13 opens a primitive bridge

Extend the [sharp next-square Pell bridge](https://github.com/eliottcassidy2000/math/blob/fc9a255e2ef4b78b5ff9e2806494860c8b640d9b/research/square-sum-2311-sharp-pell-bridge-only-prime-scale.md) on the marked 5→18 route. At integer scale g write the upper square root as 6g+h, h≥1. A bridge at that offset exists iff
```
w = 18g²+12gh+h²,     y²=23g²+12gh+h².
```
Call the bridge primitive in (g,h) if gcd(g,h)=1. **For 1≤h≤12, every solution is the h-fold dilation of the h=1 Pell family. Offset 13 is the first with a new primitive route.** For example h=13 and g=24 give w=14281, and the two square roots are 131 and 157. The square difference is 13·24², reusing the actual leg difference 18−5.

## A uniform descent plus a finite integer certificate

Put X=23g+6h and eta=24+5√23. The norm equation is X²−23y²=13h² with X≡6h mod 23. Multiply X+y√23 by a suitable integral power of eta to reduce its positive value z to [h√13,h eta √13). This does not change the congruence. The reduced rational part is (z+13h²/z)/2, so it lies in (0,89h). Also the reduced coefficient y is nonnegative, since z≥h√13.

Here is the entire integer check for the first thirteen offsets. In the small box there are only the following possible norm points with y≥0; **no test of the irrational reduction interval is needed**. A superscript multiple means multiply both coordinates.
```
h=1,...,12 : h·(6,1), h·(29,6).
h=13      : (55,6), (78,13), (377,78), (630,131).
```
To verify precisely:
```js
for(let h=1;h<=13;h++){
  const a=[];
  for(let x=1;x<89*h;x++)if((x-6*h)%23===0){
    const n=(x*x-13*h*h)/23;
    if(n>=0&&Number.isInteger(Math.sqrt(n)))a.push([x,Math.sqrt(n)]);
  }
  const want=h<=12?[[6*h,h],[29*h,6*h]]:[[55,6],[78,13],[377,78],[630,131]];
  if(JSON.stringify(a)!==JSON.stringify(want))throw Error(h);
}
```
For h≤12, each candidate is h times a known seed; multiplication by the integral unit or its inverse preserves divisibility of X and y by h. Hence h divides g. Conversely scaling any h=1 solution works. At 13 the extra seeds (55,6) and (630,131) are conjugate by the unit: (55−6√23)eta=630+131√23. They are not multiples of 13. The latter has g=(630−78)/23=24, which gives the stated primitive bridge. This also provides the complete signed-orbit description at offset 13, by the same reduction.

The coincidence at the twelve-node boundary becomes a concrete second test of the same sparse interface: changing the upper square by offsets 2 through 12 only reuses scaled old sites, while the next offset adds a new Pell seed. It is an exact norm-and-congruence claim, not a statement that the full square-sum graph has no other paths.
