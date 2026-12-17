# Every score-preserving triangle repairs the thirteen-adic defect

The [first score-preserving repair](https://github.com/eliottcassidy2000/math/blob/aa8b994fc4c186210581a000151e43589b0c280a/research/cyclic-thirteen-score-preserving-lift-sparse-triangle.md) uses the marked triangle (0,1,2), with coefficient −39/7. The [two-edge reflection classification](https://github.com/eliottcassidy2000/math/blob/f0dfd4be0df7f3fe334963e35799ca71752abc1e/research/cyclic-thirteen-optimal-two-edge-reflection-lifts.md) allows changing scores. With scores fixed, **all 286 triangle supports** give a unique persistent repair. They have six different rational magnitudes. Exactly 104 of the supports give an integer correction, and only 78 of those integers preserve the first ternary digit.

## Formula

Use the circulant skew-adjacency matrix S on Z/13 with forward differences {1,3,7,8,9,11}. Put Q_ij=χ(j−i) for the quadratic character, J the all-ones matrix, and W the sum-zero space over Q. The [integral dictionary](https://github.com/eliottcassidy2000/math/blob/b9d591b6d01d604892555eb57ec4dcaa6e97eb7f/research/tournament-ternary-thirteen-integral-simplex-and-smith-clocks.md) gives S²=−13I+J+2Q; also Q²=13I−J and S,Q commute by circulance. Consequently S⁻¹ on W is G/117, where G=S(−13I−2Q). Its first row in order 0 to 12 is
```
0, −3, 15, −3, 3, 15, 15, −15, −15, −3, 3, −15, 3.
```
For the named triangle i→j→k→i, let u=e_i−e_k and v=e_j−e_k. The correction is t(uvᵀ−vuᵀ), and is zero on the constant vector, so scores stay unchanged exactly. On W the Pfaffian ratio is
```
1 + t · vᵀGu/117.
```
For example, the ordinary rank-two determinant lemma gives the square of this ratio, and the polynomial with value 1 at t=0 fixes its sign. Equivalently an alternating rank-two update has exterior square zero. The unique collapse on W occurs at t=−117/(vᵀGu). Translating i to zero gives the same formula solely in local gaps of the triangle.

At prime 13 every relevant vᵀGu is a unit (the table below proves it). Each correction is therefore 13-integral, of valuation exactly one. The corrected rational alternating form has rank 10, since a rank-two change drops rank by at most two. Its reduction mod 13 also has rank 10, unchanged from S. Thus the integral local form splits into five unit alternating planes and no surviving nonunit plane. This certifies every higher 13-adic digit for the same exact coefficient. Conversely, the Pfaffian is affine with unit slope relative to the prescribed first digit at 13; any compatible persistent coefficient must be the displayed one. For minimum support, a nonzero skew correction with zero score cannot use one or two edges; with three edges its support is necessarily a triangle and the oriented coefficients agree.

## Complete height spectrum

| Abs. vᵀGu | Abs. t | Labelled triangle supports | t≡0 mod 3? |
|---:|---:|---:|:---|
| 3 | 39 | 78 | Yes |
| 9 | 13 | 26 | No |
| 15 | 39/5 | 78 | Yes |
| 21 | 39/7 | 39 | Yes |
| 27 | 13/3 | 39 | Not 3-integral |
| 45 | 13/5 | 26 | No |

Thus the smallest rational edit in absolute value is 13/5; the smallest integer edit is 13. If an integer edit must also preserve the ternary first digit, the only possible absolute value is 39. The coincidence between the 195 rational triangles preserving the first ternary digit and the 195 unrestricted reflection-pair supports is **only a count**; the supports and constraints differ. This table does not reach the ternary three-plane target.

## Replay and archive inputs

```js
const g=[0,-3,15,-3,3,15,15,-15,-15,-3,3,-15,3], n=13;
const mod=x=>(x+n)%n, out={};
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  const h=Math.abs(g[mod(i-j)]-g[mod(k-j)]-g[mod(i-k)]);
  out[h]=(out[h]??0)+1;
}
if(JSON.stringify(out)!==JSON.stringify({3:78,9:26,15:78,21:39,27:39,45:26}))throw Error('spectrum');
```
An independent check recomputed the 12-by-12 Pfaffian for all triangles at t=0 and t=1. It matched 351+3t·vᵀGu each time.

The [marked-lattice card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) separates a stable direction from its precise integral scale. [Runner M3c score and circulation](https://github.com/eliottcassidy2000/math/blob/a6d713ced06c0bacf535a273cf9a5d1407f32858/research/m3c-frieze-simplex-score-circulation-volume.md) supplies the sum-zero restriction; otherwise a two-edge mark could solve a different problem. The [Petersen golden transport](https://github.com/eliottcassidy2000/math/blob/f3f57d660ecf65bb215971f185a3405a19107791/05-knowledge/results/petersen_golden_seams_20261203/ARITHMETIC.md) motivates pricing a named correction rather than recording only rank. These are local frieze edits, not a literal tournament at higher precision, a Mondrian port, or a prime-wall proof.
