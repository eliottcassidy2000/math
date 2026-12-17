# The expensive depth-2/4 type has a direct admissible family

The [forced-depth-three theorem](https://github.com/eliottcassidy2000/math/blob/3f803a9f8e352632a405419f841dcd5df3d2268a/research/gilbreath-short-overlap-forces-depth-three-and-type-spans.md) excludes the depth-2/4 combination below half-span 8q/3. The type does occur at linear span in q, with exact transfer q, full valuation matching, and joint admissibility without scaling on infinitely many rungs.

Let q=2^s, s≥4, and r=q/4. Use the two five-gap windows
```
A=(1,r+2,7r+2,r+2,2),    B=(1,r+2,3r+2,5r+2,2).
```
They have the same endpoint marks, same sum, and top differences only ±q. Their successive absolute differences are
```
A: (r+1,6r,6r,r)        B: (r+1,2r,2r,5r)
   (5r−1,0,5r)             (r−1,0,3r)
   (5r−1,5r)               (r−1,3r)
   (1)                     (2r+1).
```
The entire valuation triangles match: r is a multiple of 4, the small even entries in the tops all have valuation one, r,3r,5r share valuation, and 2r and 6r share valuation. The interior zero flag is present on **both sides**, so it is not read as a discrepancy. The first positive strict drop is at depth 4 for A and 2 for B. Their joint half-span when concatenated at one common site is 18r+18=9q/2+18. This is not asserted optimal.

For A then B this joint pattern is admissible precisely when s≡0 mod 4; for B then A it is admissible precisely when s≡0 or 4 mod 12. The 11 accumulated full-gap offsets are even. At odd primes through 11 one can take the half-sums, since multiplying by 2 is invertible. Their modular dependence is solely on r mod (3·5·7·11), whose doubling exponent period is 60. The following exact finite check proves both orientations. Larger primes exceed the number of sites. Thus the short-shift result genuinely marks a transition: past its lower span fence the same middle zero can persist in both tapes, allowing the first drop to bypass depth three. Neither admissibility nor the signed phase proof gives prime occurrence or a conclusion about the prime-2 wall.

```js
for(let s=4;s<64;s++){
 let pass=[false,false];
 for(let order=0;order<2;order++)pass[order]=[3,5,7,11].every(p=>{
  let r=1;for(let k=0;k<s-2;k++)r=2*r%p;
  const A=[1,r+2,7*r+2,r+2,2],B=[1,r+2,3*r+2,5*r+2,2];
  let z=0;const P=[0,...(order?[...B,...A]:[...A,...B]).map(x=>z=(z+x)%p)];
  return new Set(P).size<p;
 });
 if(pass[0] !== (s%4===0)||pass[1] !== (s%4===0&&s%12!==8))throw Error(s);
}
```
