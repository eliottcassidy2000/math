# Cyclic thirteen frieze rank over every real number field

The [real/rational gap](https://github.com/eliottcassidy2000/abstract-structures/blob/fc4fdef13bef4edd5100f5173fe5891867df8c2c/concepts/guarded-computation/cyclic-thirteen-frieze-real-three-plane-rational-six-plane-gap.md) for the signed cyclic tournament on thirteen labels has a complete coefficient-field interpolation. Let K be any real number field and d=[K∩Q(ζ₁₃):Q]. Keeping every original real sign and full cyclic translation symmetry, the minimum number of determinant planes is

| d | 1 | 2 | 3 | 6 |
|---|---:|---:|---:|---:|
| minimum planes | 6 | 3 | 4 | 3 |

The d=3 case is the new one: a cubic field improves the rational answer but cannot attain the quadratic answer. All centered scores remain exactly zero.

Write the circulant entries as f(j−i). Galois conjugacy over K makes the zero-frequency set a union of cosets of the subgroup of (Z/13)* of order 12/d. Complex conjugation belongs to this subgroup because K is real. Thus the nonzero skew rank must be a multiple of 12/d. The [real sign certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/fc4fdef13bef4edd5100f5173fe5891867df8c2c/concepts/guarded-computation/cyclic-thirteen-frieze-real-three-plane-rational-six-plane-gap.md) rules out rank≤4 even with arbitrary real weights. This gives all lower bounds. At d=1 use ordinary unit weights; at d=2 or 6 use the positive quadratic weighting in that same note. Only the rank-eight cubic construction remains.

## Remove one cubic packet without losing a single real sign

Start with the unit sign row, with representatives w=(1,−1,1,−1,−1,−1) on steps 1,…,6. The cubic subfield fixes the subgroup ±{1,5}. Drop precisely those four Fourier modes. This projector and the unit row are invariant under that subgroup in the coefficient Galois action, so the surviving row coefficients are in the real cubic subfield. In real coordinates set L_k=∑_(j=1)^6 w_j sin(2πkj/13); the new weights are
```
w'_j=w_j−(4/13)[L₁ sin(2πj/13)+L₅ sin(10πj/13)].
```
The six signs remain (positive,negative,positive,negative,negative,negative). Here is a rational sign certificate: use the rounded sine numerators (465,823,993,935,663,239)/1000, odd-extended mod 13, from the cited real sign proof. Each error is below 1/1000. The approximate Fourier numerators are (−1202,2248,−1202,1202,2248,2248)/1000, so no retained mode vanishes. Clearing the common denominator 13·10⁶, the six approximate weights are
```
9274024, −113960, 10373928, −6355432, −5631016, −20258408.
```
The total error in each scaled number is at most 4(12000+1202+2248)=61800: each sine is at most one and each L approximation error is at most 6/1000. Thus even the narrow second sign is exact. The weighted rank is eight, so the form decomposes into four planes over the cubic field.

## Smaller integral witness when weighted translations may break

The [fixed integer, sign-preserving, centered ternary lift](https://github.com/eliottcassidy2000/math/blob/b6f074c91cc095fabdb33a77f32b5f443141c550/research/cyclic-thirteen-fixed-integer-sign-and-ternary-score-lift.md) previously had largest bracket 220. A different set of six anchors and a different dependent column reduce the upper bound to **136**, still with one fixed rank-six integer table and the original mod-3 margins. No optimal-height claim is made.

~~~js
const P=[[0,13,-4,-13,-4,4],[-13,0,13,13,-4,-4],[4,-13,0,-4,-13,-4],[13,-13,4,0,-4,13],[4,4,13,4,0,13],[-4,4,4,-13,-13,0]],U=[[2,0,0,2,0,-2,0,0,-2,8,-8,8,-8],[0,2,0,3,0,-4,0,0,-1,8,-7,5,-6],[0,0,2,-2,0,-1,0,0,3,-2,3,-4,1],[0,0,0,1,2,-3,0,0,-4,8,-6,7,-5],[0,0,0,-4,0,1,2,0,3,-8,5,-6,7],[0,0,0,-3,0,2,0,2,-1,-2,1,-3,4]];
const C=Array.from({length:13},(_,i)=>Array.from({length:13},(_,j)=>
 U.reduce((s,v,k)=>s+v[i]*P[k].reduce((t,x,l)=>t+x*U[l][j],0),0)));
const F=new Set([1,3,7,8,9,11]);
for(let i=0;i<13;i++){
 if(C[i].reduce((s,x)=>s+x,0))throw Error("score");
 for(let j=0;j<13;j++){
  const t=i===j?0:F.has((j-i+13)%13)?1:-1;
  if(Math.sign(C[i][j])!==t||(C[i][j]-t)%3)throw Error("sign or residue");
 }
}
if(Math.max(...C.flat().map(Math.abs))!==136)throw Error("height");
~~~
