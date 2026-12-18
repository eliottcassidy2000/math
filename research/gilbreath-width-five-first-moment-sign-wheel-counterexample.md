# A first cumulative moment fails at width five, even with every comparison sign

The [width-four hidden-moment result](https://github.com/eliottcassidy2000/math/blob/b18e4d543ae9a26c9fc45a313bd85bc25c4ae89c/research/gilbreath-complete-sign-masks-hidden-prefix-moment.md) fixes endpoints and span, then reads the only unknown cumulative site by its first moment. At width five one more site can move. The first moment no longer suffices, even with the full sign tape (ties included), any prescribed finite bank of occupied masks, and arbitrary fixed binary precision.

Use these two positive half-gap templates:

    (4805,6901,3536,6993,8457)
    (4805,7741,1856,7833,8457).

The gap perturbation is (0,840,−1680,840,0), hence only the second and third interior cumulative sites change, by +840 and −840. The first cumulative moment is exactly conserved, along with both endpoint gaps and the span. The two ordered sign tapes, read from top to bottom and left to right with −,0,+ encoded as 0,1,2, are both 2022220022. The apices are 724 and 2404.

For any given finite prime bank and fixed binary precision 2^m, multiply both templates by K divisible by every prime of the bank and by 2^m. The common masks in that bank are the singleton zero in normalized cumulative coordinates, both tapes are identical mod 2^m, and the same nonzero apex difference scales by K. The templates can also be made jointly **all-prime admissible**: include every odd prime at most 12 in K; larger primes cannot be exhausted even by the union of the two six-site patterns. This last union is only a wheel test; its overlapping patterns are not asserted to be simultaneously consecutive prime windows. Individually, all-prime admissibility holds as well.

## The exact moment repair

At width k, endpoint gaps and span pin S_0,S_1,S_(k−1),S_k, so there are k−3 unpinned cumulative sites in increasing order. Their first k−3 power sums recover them over the integers: Newton identities recover the monic polynomial with those roots, and the increasing order recovers the sites themselves. At width five, if the two unpinned sites are u<v, their first two moments recover u+v and uv and hence their order. The example proves that this second moment cannot be dropped in favor of the listed marks. This is exact integer recovery, not a modular uniqueness claim in small characteristic, not an actual prime collision, and not a result on the leading Gilbreath column.

```js
function read(w){
 let S=[0],a=w.slice(),g="";
 for(const x of w)S.push(S.at(-1)+x);
 while(a.length>1)a=a.slice(1).map((x,i)=>{
  g+=String(1+Math.sign(x-a[i]));return Math.abs(x-a[i]);
 });
 return [S.reduce((x,y)=>x+y,0),g,a[0]];
}
const A=read([4805,6901,3536,6993,8457]),B=read([4805,7741,1856,7833,8457]);
if(A[0]!==B[0]||A[1]!==B[1]||A[1]!=="2022220022"||A[2]!==724||B[2]!==2404)throw Error([A,B]);
```
