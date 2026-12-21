# A random matching proof of the cubic gauge cutoff at 15

[Littlewood's five-interchangeable-name obstruction](https://github.com/eliottcassidy2000/math/blob/8f8203689fd3d85f5c7d5a2242fb2d0b6ada1728/research/littlewood-cubic-gauge-no-five-interchangeable-names.md) forces at least 392 relevant swaps for a putative cubic gauge at half-weight 15. [Erdős closed the case](https://github.com/eliottcassidy2000/math/blob/a34fd7aa650f0bd0642ffa07e5a15fa819df666b/research/erdos-halfweight-fifteen-no-cubic-gauge.md) via a further transposition estimate on ternary derivatives. Independently, the sharper support statement below needs no ternary alphabet. It patches two views: a cube gives a sharp degree-based nonzero fraction, while the matching incidence register prevents too many of those cubes from being identically zero.

**Lemma.** Any nonzero, complement-even real polynomial function of degree <=2 on the 14-of-28 slice is nonzero on at least 2/9 of that slice.

Take a uniformly random perfect matching M of the 28 names. Its transversal cube chooses one endpoint of every matched pair. A uniform transversal of a uniform matching is uniform on the slice by permutation symmetry. If the restriction of g to this cube is not zero, its nonzero fraction is at least 1/4, by the Boolean-cube degree support bound. That bound follows inductively by taking a nonzero degree-lowering coordinate difference: wherever the difference is nonzero, at least one of the two original values is nonzero. A nonzero constant has full support.

It remains to bound Z, the event that the entire transversal cube vanishes. A constant nonzero g has Z empty. Otherwise, swaps preserving g partition coordinates into equivalence classes, because transpositions along a chain generate the within-class permutations. Fix one class of size u<=14. Every pair across its cut is relevant. Condition on a given relevant pair (i,j) being matched. On transversals, vary the choice of this pair alone. The conditional difference of g is affine linear in the other 26 bits; its coefficient vector cannot be constant, because on the balanced 13-of-26 slice that would make the difference constant, and complement-even g makes this difference complement-odd. Thus if Z occurs, the matching on the remaining 26 names must pair equal linear coefficients. Some smallest coefficient class has size s<=13. If s is odd no such matching exists. If even, the probability the class pairs internally is (s−1)!!(25−s)!!/25!!, at most 1/25 (at s=2; consecutive even-size ratios are (s+1)/(25−s)). Therefore Pr(Z | e in M)<=1/25 for every cut edge e.

Let K count the cut edges in M. Then E K=u(28−u)/27 and E[K 1_Z]<=E K/25. For any positive integer t,
`
   Pr(Z) <= Pr(K<t) + u(28−u)/(27*25*t).
`
The mass of K=j is binom(u,j) binom(28−u,j) j! (u−j−1)!! (27−u−j)!! / 27!! for j≡u mod 2. The choices t=1,2,1,2,3,2,3,4,3,4,3,4,5,4 for u=1,...,14 put the bound at <=1/9 in every case. This tiny certificate is exact; no sampling or assumption about the derivatives' forms is needed:
```js
const t=[1,2,1,2,3,2,3,4,3,4,3,4,5,4];
function C(n,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;}
function df(n){let z=1n;for(;n>0;n-=2)z*=BigInt(n);return z;}
function fac(n){let z=1n;for(;n>0;n--)z*=BigInt(n);return z;}
const D=df(27);
for(let u=1;u<=14;u++){
  let tail=0n;
  for(let j=u%2;j<t[u-1];j+=2)
    tail+=C(u,j)*C(28-u,j)*fac(j)*df(u-j-1)*df(27-u-j);
  const K=BigInt(27*25*t[u-1]);
  if(9n*(tail*K+D*BigInt(u*(28-u)))>D*K)throw Error("failed at "+u);
}
```
So g is nonzero on at least (1−1/9)/4=2/9 of the slice.

**Application.** For a relevant swap of a complement-odd Boolean cubic f on 15-of-30, condition on the two swapped names being split. The difference on 14-of-28 is a nonzero complement-even quadratic; the probability of a split is 15/29. Each relevant swap thus changes f with probability >=(15/29)(2/9)=10/87. Pure Johnson degree three gives eigenvalue 3(30+1−3)=84 for the Laplacian sum of 1−swap; on a ±1 function its Dirichlet form is twice the sum of swap influences. But 392(10/87)>42. Contradiction.

Thus the normalized-face argument and the witnesses at m=3 and m=5 give the exact same odd-half-weight classification as Erdős. The reusable addition is the alphabet-free quadratic support certificate from random pairing cubes.