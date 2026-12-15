# A two-anchor signed board for Wang's real-power second moment

[Wang, Discrepancy of sums of real powers and second-moment estimates, v1](https://arxiv.org/html/2612.20263v1) uses a frequency-uniform second-moment upper bound for the fractional phases αn^θ (θ<43/117); together with pointwise bounds this gives sharp k=2,3 discrepancy in that range. The following is an exact dictionary for the moment's pairwise data. It does not reproduce Wang's analytic estimate.

## Keep signed areas, not just their signs

For arbitrary unit vectors v_i=(cos φ_i,sin φ_i), retain the skew comparison A_ij=det(v_i,v_j). It is a weighted tournament whenever no value is zero; zeros can be separately marked. Choose anchors u,v with d=A_uv≠0. For any i define

    a_i = A_iv/d,   b_i = A_ui/d.

These are exact coordinates: v_i=a_i v_u+b_i v_v. If any named witness i has a_i b_i≠0, the unit-length constraint recovers the missing mixed inner product:

    c=<v_u,v_v>=(1−a_i²−b_i²)/(2a_i b_i).

Then the whole symmetric Gram board is G_ij=a_i a_j+b_i b_j+c(a_i b_j+a_j b_i). No separate cosine mark is needed. With φ_i=2πh α i^θ, this gives the precise summand in Wang's weighted moments:

    |Σ_i exp(i φ_i)|² = (Σ_i a_i)²+(Σ_i b_i)²+2c(Σ_i a_i)(Σ_i b_i).

It works with real row weights as well, inserting them in the sums. The geometry behind the third read is not the number of vertices: it is the presence of three distinct unoriented lines. The third unit vector supplies the mixed coefficient of the quadratic form on the shared two-anchor frame.

## Exact residual ambiguity

If every a_i b_i=0 then all vectors lie on the two anchor axes. The area data determine |c|=sqrt(1−d²), but not its sign, unless |d|=1. For example v_u=(1,0), v_v=(c,d) versus (−c,d) give the same skew board and two different moments when (Σa_i)(Σb_i)≠0. The one additional bit sign(c) is both necessary in that instance and sufficient for all weighted sums. If no nonzero anchor exists, all vectors lie on one unoriented line and the all-zero skew board does not recover their signs; directly retain the comparisons v_i·v_u∈{−1,1}, or just their aggregate if only one unweighted moment is needed.

The signs of the arcs alone cannot estimate even one frequency's moment up to a positive universal multiplicative constant. For even n, take two increasing phase lists inside an open semicircle. In one, all phases lie within δ of zero. In the other, half lie within δ of zero and half within δ of π, all with total angular span strictly less than π. Both sign boards are transitive with exactly the same labeling, while the first sum has modulus ≥n cos δ and the second has modulus O(nδ). This is an obstruction for arbitrary phase lists, not a counterexample for the particular real-power sequence.

## What remains arithmetic

The exact moment uses only two anchored rows and one third-line normalization per frequency. Its diagonal and off-diagonal parts are unchanged, so the representation cannot on its own bound near-resonant phases. It tells which information not to drop when transporting a Fourier calculation to an orientation model. In the related [marked-frame quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/b16baba968a103de7ddde6218b3d7611753fa77d/abstract-concepts/graded-quotient-versus-finite-coset-tiling.md), reduction can miss one mixed integral direction. Here the missing parameter is literal: the last mixed entry of a rank-two Gram matrix. Unlike the source comparison, it has a unique local solution whenever the third line is represented.

## Integer replay

This checks the mixed-entry reconstruction exactly on rational unit vectors, skipping just the stated exceptional directions.

```js
const P=[];for(let u=-5;u<=5;u++)for(let v=1;v<=5;v++){const a=BigInt(u),b=BigInt(v);P.push([b*b-a*a,2n*a*b,b*b+a*a]);}let passed=0;
const det=(i,j)=>i[0]*j[1]-i[1]*j[0];
for(const u of P)for(const v of P){const d=det(u,v);if(!d)continue;for(const i of P){const a=det(i,v)*u[2],b=det(u,i)*v[2],D=d*i[2];if(!a||!b)continue;
if((D*D-a*a-b*b)*u[2]*v[2]!==2n*a*b*(u[0]*v[0]+u[1]*v[1]))throw Error('identity');passed++;}}
console.log(passed);
```
