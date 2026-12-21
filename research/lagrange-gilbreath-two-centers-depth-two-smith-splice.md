# Two center marks restore the depth-two Gilbreath magnitude splice

**Unconditional.** Two full 10×10 boards on actual consecutive prime quadruples realize this effect. Fix the shared central half-gap to 15 in the first board and 18 in the second. Both outside half-gap palettes are 3,6,…,30. The normalized depth-two cell is

    F_z(x,y) = ||x−z| − |y−z||.

Each center alone has rational rank six. Stack their readouts on the same left coordinate x (right addresses are ordered pairs (z,y)): the rank is **ten**. The actual Smith factors are 3,3, seven 6s, and 30. The stacked mod-2 board is still rank two: F_z(x,y)=x+y mod 2, independently of z. The two boards are separately witnessed, with distinct starting primes allowed, not simultaneously placed at one root or run.

This builds on the [arithmetic cut card](https://github.com/eliottcassidy2000/abstract-structures/blob/14a7e559781db518395629ff377d6daa64e0c3e0/abstract-concepts/arithmetic-cut-rank-versus-parity-shadow.md), [Hadamard's interval-overlap theorem](https://github.com/eliottcassidy2000/math/blob/62099a428724c1b592f2a2ba983b4de0be27da48/research/hadamard-gilbreath-restricted-distance-overlap-matching.md), and the [depth-one prime rectangles](https://github.com/eliottcassidy2000/math/blob/acddc3e0bcf21cbe674427caba58db8636c5d0b1/research/lagrange-gilbreath-prime-half-gap-cartesian-cut-rank-ten.md). Depth two keeps the same central gap in every splice within each board, and folds each shore before taking distance.

## General two-mark principle

For a finite common palette S of at least three distinct real heights and a center z, the folded palette |S−z| has at least two distinct heights. Its distance matrix is invertible over the reals (by consecutive differences and the common-endpoints calculation). Thus the kernel on the original named coordinate space consists exactly of opposite coefficients on pairs x,2z−x with both in S, and zero at every singleton. With two different centers the union of reflection-pair edges consists of paths and isolated vertices. An alternating cycle would iterate the composition of the two reflections, a nonzero translation, back to its starting point. An endpoint coefficient must vanish (the missing other reflection makes it a singleton), and this propagates along the path. Hence two different marked centers always recover the entire rational space, even if neither alone is nonsingular. Keeping only parity conflates the centers.

## Exact evenly spaced ladder

Normalize to S={1,…,2m}, m≥2, with centers m,m+1. Each folded palette is {0,…,m}, so each center has rank m+1. For the stacked operator the integral Smith factors are:
    
    m even: 1,1, and 2m−2 copies of 2.
    m odd:  1,1, 2m−3 copies of 2, and 2m.

Here are local proofs at every prime power, which together determine the Smith factors. Write q_t for the sum of the coefficients of the x-labels in folded shell t. The folded distance readout is Dq, with D[i,t]=|i−t|. Its row differences, and differences between those, are respectively sign steps and twice individual interior-shell reads.

For an odd modulus p^k, Dq=0 iff q_t=0 at all 1≤t<m and q_0=q_m=t_0 with m t_0=0. The interior conditions say opposite coefficients along every reflection pair, and the two boundary labels for each center must have equal coefficients t_0. The union graph has two paths, one for each parity, with m vertices each. Indeed reflection preserves parity, each parity has exactly two degree-one vertices (the four endpoints are 1,m,m+1,2m), and there are no cycles. If m is even, the endpoints of each path belong to the *same* center's singleton shells. They must agree, but the path has odd length, so they must both be zero. If m is odd, each path links *different* centers' singleton shells and has even length. The endpoint coefficients therefore all agree and leave one parameter killed by m. This proves the complete odd-primary assertion, including higher powers.

At 2 the rank mod 2 is two. To see that no nonunit Smith factor is divisible by 4, suppose Dq=0 mod 4 for both centers. Twice each interior-shell sum vanishes, so the original coefficients have constant parity along each of the two paths. Let V be their total sum. The first folded row difference for center z gives 2v_z−V=0 mod 4. Applying it to both consecutive centers forces the two path parities to agree. If all coefficients were odd, then V=2 mod 4. Subtracting the two zeroth folded rows gives 2Σ_(x≤m)v_x−V=0 mod 4, so m would be odd. But the zeroth row at center m then has odd dot product mod 2, since Σ_x|x−m|=m². Contradiction. Every mod-4 kernel vector is therefore even; this is precisely the exclusion of extra Smith valuation beyond 1. Scaling the matrix by 3 gives the verified ten-label example.

More generally, the even/odd ladder occurs at every m *conditional on Dickson's conjecture for four linear forms*: scale the labels by 3 and force each skipped odd position composite using its own prime larger than the span, as in the depth-one note. All four target offsets agree mod 2 and mod 3, and each larger non-guard prime sees at most four forms, fewer than its size. This does not supply a common root or consecutive blocks of unbounded rank unconditionally. Nor does it bound Gilbreath's leading column or parity/divisibility runs.

## Unconditional prime replay for m=5

The arrays list the smallest found starting primes per cell. Independent trial division checks every integer between the first and fourth prime, not only the four chosen labels. The output maxima are 45356231 and 73944419.

```js
const X=[3,6,9,12,15,18,21,24,27,30], Z=[15,18];
const W=[[[8887,31271,67987,251701,303151,299771,261881,136993,3987317,3739663],[16369,69767,66179,55721,134597,448519,639169,1182031,1630261,1243169],[103123,79433,63131,769339,250871,1219129,2464963,2237171,1749731,9138589],[153817,320767,171179,626963,780499,1354687,2150543,1718947,357859,13488149],[228647,498271,110651,716003,642427,2515757,3252061,3730033,9171467,15021239],[328177,1441771,802037,1921327,69557,6878167,2324743,3039353,4525627,6675397],[598571,1148177,2664721,3086861,782539,5260009,4093637,15588899,33132667,7676041],[388573,515429,6431093,3111491,5217943,6706969,4862863,18119363,21108929,39045221],[2355799,130873,5008919,5136893,1781119,10264217,12813707,10710277,45356093,12351049],[427621,2914741,4019251,8029097,11019643,11982721,6403511,22792531,5522617,15060719]],[[22811,91867,15817,121721,328171,4517431,1170857,1985897,3185321,2683217],[537079,338791,317491,180799,246391,704309,2385451,7397171,2761609,5419049],[120103,238573,2288509,373073,69539,1640953,1424023,1848449,6474119,13789679],[152123,484927,407059,2579453,2308297,5019043,2438179,3898183,2061733,7338907],[215587,24251,513173,1085521,4720981,3098531,5333981,8440673,6107053,1544663],[704321,913067,3909817,1216177,2347591,5321191,6912797,6940441,8108011,11051357],[1998839,1031189,2034061,416719,5519489,2336629,19861801,5766161,12654371,19097279],[1460773,4501733,22108529,3478513,15166399,12072469,20977393,7350899,35509373,37042583],[3476203,4322119,9227389,6062627,5212583,25797727,26153537,26666779,45088103,26782439],[1488241,1414741,19771387,4179743,6141077,9324257,11997691,30913117,44820497,73944263]]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
for(let k=0;k<Z.length;k++){let last=0;
 for(let i=0;i<X.length;i++)for(let j=0;j<X.length;j++){
  let a=W[k][i][j],b=a+2*X[i],c=b+2*Z[k],d=c+2*X[j];
  for(let t=a;t<=d;t++)if(prime(t)!==[a,b,c,d].includes(t))throw Error([k,i,j,t]);
  last=Math.max(last,d);
 }
 console.log(last);
}
```
