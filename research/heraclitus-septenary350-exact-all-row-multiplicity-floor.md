# The all-row multiplicity floor on both 350-row Fano carriers

The two [350-row Fano carriers](https://github.com/eliottcassidy2000/math/blob/e9ceec3e76455d11c23a6b42d7cacaf08b1277a6/research/septenary39-target-specific-cofinite-carriers-350.md) have positivity conductor 23, and [requiring full support under order 21](https://github.com/eliottcassidy2000/math/blob/b8210a9fdcab60340fc4a9cdf439d0e5123c5e7f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md) raises it to 43. Let t be a common lower bound on the multiplicity of **each individual permutation** in the carrier.

- For every integer t≥2, the exact normalizer-invariant scales are **20t + ⟨4,7,13⟩**. The first is 20t and every scale from 20t+11 onward works, with 20t+10 excluded.
- The first scale **20t** is also exact if all symmetry is dropped, for every t≥1.
- For t=1 the complete scale law is the same even without symmetry: below 43 the allowable scales are **20, 27, 32, 33, 34, 36, 37, 38, 39, 40, 41**, and all scales ≥43 work.

This strengthens the carrier-specific classification, not the unrestricted width-39 bound.

## Three coefficients force all the lower exclusions

Use the [exact reduced coordinates](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md) (d,h,y,c), with h≡y mod 2. Four actual orbit multiplicities are

    (3d−17h−4y+c)/8,  (−5d+31h+12y+c)/8,
    (d−4h−3y−c)/2,   (−d+8h+y−c)/2.

Each must be at least t. Lower-bound c using the first expression and upper-bound it with the third, then lower-bound it with the second and upper-bound it with the fourth. For s=3h+y this gives

    (6d+10t)/13 ≤ s ≤ (4d−10t)/7.

In particular d≥20t, even over the reals. Write f=d−20t and s=10t+2z. The parity condition forces integer z, hence ceil(3f/13)≤floor(2f/7). This excludes f=1,2,3,5,6,9,10. All other nonnegative offsets belong to ⟨4,7,13⟩: below 11 the survivors are 0,4,7,8, and 11,12,13,14 are in the semigroup and give the tail by adding 4.

## Finite witnesses certify every t≥2

The first offsets in each residue modulo 7 are (0,8,16,17,4,12,13). The integer (h,y,c) witnesses below give all seven offsets for t=2,3,4,5 on **both** carriers:

    2: [[6,2,6],[7,3,3],[8,4,8],[8,4,5],[6,4,2],[8,2,4],[8,2,9]]
    3: [[9,3,9],[10,4,6],[11,5,3],[11,5,8],[9,5,5],[11,3,7],[10,6,7]]
    4: [[11,7,7],[12,8,4],[13,9,9],[14,6,11],[12,6,8],[13,7,5],[13,7,10]]
    5: [[14,8,10],[15,9,7],[16,10,12],[16,10,9],[15,7,11],[16,8,8],[16,8,13]]

Add the t=4, d=80 witness as often as needed to transfer from t=2,3,4,5 to every higher floor. Then add the published scale-seven bank to fill the required residue. These operations only raise multiplicities.

For asymmetric banks, sum all 21 normalizer translates. The new scale is 21d, and each orbit coefficient must be at least 21t and divisible by 21 divided by its orbit size. The homogeneous inequality above proves the first-scale bound d≥20t for every t. At t=1 the same norm condition excludes exactly the missing scales below 43; the surviving scales have symmetric witnesses. It would be incorrect to impose h≡y mod 2 *after dividing* each averaged coefficient by 21 without also checking its orbit stabilizer. No equality of the entire asymmetric scale set for t≥2 is claimed.

## Integer replay

Run the [350-coordinate replay](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md) through `result` and `model(d)`. The code below evaluates all orbit coefficients in units of 1/16, so the positivity and stabilizer predicates remain integer checks.

```js
const R=[[2,[[6,2,6],[7,3,3],[8,4,8],[8,4,5],[6,4,2],[8,2,4],[8,2,9]]],[3,[[9,3,9],[10,4,6],[11,5,3],[11,5,8],[9,5,5],[11,3,7],[10,6,7]]],[4,[[11,7,7],[12,8,4],[13,9,9],[14,6,11],[12,6,8],[13,7,5],[13,7,10]]],[5,[[14,8,10],[15,9,7],[16,10,12],[16,10,9],[15,7,11],[16,8,8],[16,8,13]]]];
const offsets=[0,8,16,17,4,12,13];
const V16=result.map(t=>t.k.map(row=>row.map(([a,b])=>{
 const n=Number(a),z=Number(b);
 if(16%z)throw Error("denominator");
 return n*(16/z);
})));
function x16(i,d,h,y,c) {
 return V16[i].map(([a,b,e,f])=>a*d+b*(h-y)+e*2*y+f*c)
  .concat(16*(h-y),32*y,16*c);
}
for(let i=0;i<2;i++){
 for(const [t,row] of R)for(let j=0;j<7;j++){
  const [h,y,c]=row[j],d=20*t+offsets[j];
  if(!x16(i,d,h,y,c).every(w=>w%16===0&&w>=16*t))throw Error("floor witness");
 }
 const yes=[];
 for(let d=1;d<43;d++){
  let ok=false;
  for(const [h,y,c,n] of model(21*d))for(let j=0;j<n;j++){
   const M=x16(i,21*d,h,y,c+8*j);
   if(M.every((w,k)=>w>=16*21&&w*result[i].sz[k]%(16*21)===0))ok=true;
  }
  if(ok)yes.push(d);
 }
 if(yes.join()!=="20,27,32,33,34,36,37,38,39,40,41")throw Error("norm floors");
}
```
