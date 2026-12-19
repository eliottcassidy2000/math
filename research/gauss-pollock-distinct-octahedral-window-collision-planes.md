# Seven distinct octahedral terms for all but boundedly many targets in the two-solid window

Let O(n)=(2n³+n)/3. For every dyadic a≥4 and positive c, **all but O(1)** of the integers
`6O(a)+O(c)+4aQ,   a²/2≤Q<a²`
have seven pairwise distinct positive octahedral summands with singleton c fixed. The constant is absolute, uniform in a,c. The [two original charts](https://github.com/eliottcassidy2000/math/commit/7ea7e4a7914f25e15116f6f0d32eeea964799b0d) suffice for this assertion. Their explicit repeating shell Q=39(a/8)² can also be repaired by a separate construction for every dyadic a≥16, still with c fixed. This does not select a,c for an arbitrary target.

## Large reduced shells avoid a finite list of planes

If Q is a sum of three squares, use indices a±rᵢ for a representation Q=Σrᵢ². Positivity is automatic. If Q=4^e(8j+7), set D=Q−a²/2. Then D/4^e≡7 mod 8 and the earlier shear uses
`D=w²+2(y²+yz+z²),  a/2±(y−z), a±w, 3a/2±(y+z)`
for the six indices. The vector s=(w+2y+z,w−y+z,w−y−2z) has squared norm 3D. Independent sign changes of s can make all three entries congruent mod 3, allowing inversion to integer w,y,z. Then permuting y,z,−y−z to put the closest pair in the first two places makes all six indices positive.

In either chart every collision among the seven indices is a proper affine plane in its three-square variables. The coefficients of the six linear forms are pairwise different, and each is nonzero; this also handles collisions against the constant singleton. In the shear forbid the inverse images of those planes for all eight sign changes and all six choices of the ordered pair from the zero-sum triple. The number of planes is absolutely bounded. If the three-square norm is divisible by 4, all coordinates are even. Divide by the full dyadic scale in the coordinates, turning the norm into M≠0,4,7 mod 8 and keeping the forbidden sets affine planes. Siegel's lower bound for three-square representations gives ≫ε M^(1/2−ε) lattice points ([Rudnick–Wigman–Yesha, §4, (4.1)](https://www.numdam.org/item/10.5802/aif.3068.pdf#page=21)). A plane contains Oε(M^ε) of them uniformly in the plane ([Maffucci, (1.9)](https://arxiv.org/pdf/1611.00571#page=4)). Thus all sufficiently large reduced norms avoid every collision. This uses an ineffective lower bound; no numerical threshold is claimed.

## Small reduced shells contribute only a constant

In the paired chart [a²/2,a²) allows at most one power-of-four dilation of each remaining bounded reduced norm. In the shear chart 3D/4^e is bounded, so only finitely many reduced d=D/4^e are involved. For each d≡7 mod 8 choose one representation d=w²+2(y²+yz+z²). Its w is odd; y=−z is impossible by reducing mod 8. If y=z, replace (y,z) by (y,−2y) from the same zero-sum triple. Then the three radii |w|,|y−z|,|y+z| are positive. With M_d their maximum, for 2^e M_d<a/4 the three scaled pairs are positive and occupy three disjoint intervals. Each of the six indices is strictly monotone in 2^e, so at most six such e hit the fixed singleton c. For the other e, the lower bound 2^e M_d≥a/4 and the upper bound 4^e d<a²/2 leave only O_d(1) exponents. Sum over the finite list.

## An exact chart miss and a repair at the same Q

Put a=8t with t dyadic, Q=39t². The paired chart fails the three-square test. In the shear D=7t²; every norm-21 three-square vector, after dividing by t, is a signed permutation of (4,2,1). Aligning the residues mod 3 gives |w|=t and zero-sum triple ±(2t,−t,−t). The resulting six-index multisets in units of t are {1,7,7,9,11,13} and {4,4,7,9,10,14}; both repeat. This is a limitation of those charts, not of the target.

At a=32 the disjoint six-index sets
`{3,21,37,39,43,49}   and   {16,18,25,34,44,55}`
both have index sum 192 and cube sum 316416. These are exactly the two moments needed: for a=32b, Q=39(a/8)², scale both sets by b. Their common octahedral sum is **210944b³+64b** = 6O(32b)+4(32b)·39(4b)². The two scaled sets are disjoint, so at least one avoids any prescribed c. At a=16 there are disjoint exact sets {1,3,18,19,21,26} and {2,5,6,10,24,29}, each with octahedral sum 26400; no scaling of these latter sets is needed. This repairs the persistent shear exception at every dyadic scale a≥16.

For perspective, at a=8 the corresponding six-term target is 3312 and has no representation by six distinct positive terms, independently of any fixed-index-sum restriction. An exact exhaustive check is the recursion below. This statement pertains to the prescribed singleton c in the seven-term problem.

```js
const O=n=>(2*n**3+n)/3;
const values=[];
for(let n=1;O(n)<3312;n++)values.push(O(n));
function count(start,k,s) {
 if(k===0)return Number(s===0);
 let result=0;
 for(let j=start;j<values.length && values[j]<=s;j++)
   result+=count(j+1,k-1,s-values[j]);
 return result;
}
if(count(0,6,3312)!==0)throw Error("unexpected representation");
```
