# The cubic cutoff term sees the second-largest free share

For square-powerful edge tests use the [fractional-perfect support chambers](https://github.com/eliottcassidy2000/math/blob/737901af508a101f27c14403231e00619858d1c7/research/powerful-parts-fractional-perfect-support-signed-chamber-law.md), and suppose b≥1 bipartite components have free shares. The [leading Dickman loss](https://github.com/eliottcassidy2000/math/blob/46a0969cbbc2239b25d9b1c43b2a4ca5e21e0840/research/gauss-powerful-face-general-dickman-onset-codimension.md) is quadratic. Its cubic correction can separate graphs with the same quadratic coefficient.

For a uniformly sampled legal signed chamber, let k_j denote a shore size of the component ranked j-th by absolute share, largest first. Set k_2=0 if b=1. At prime cutoff T^((1−h)/2), the lost fraction of the untruncated leading constant is

    b E[k₁] h²
    + (2b/3) { (2−b) E[k₁] − E[binom(k₁,2)] + (b−1) E[k₂] } h³
    + O(h⁴).

This is the relative loss inside the asymptotic leading constant, not the absolute change in a finite integer sample.

## Expansion on a chamber

The absolute share coordinates are uniform order statistics on [0,1]. For magnitude r only the larger shore pays near onset, and only when x=(1−r)/2<h. Each of its k vertices pays the Dickman factor 1−D where D=log(1−x)−log(1−h). Thus its combined loss is

    k(h−x) + k(h²−x²)/2 − binom(k,2)(h−x)² + O(h³),

uniformly on 0≤x≤h. The largest statistic has density b r^(b−1); use r=1−2x and integrate. Its quadratic coefficient is bk, and its cubic coefficient is (2b/3)[(2−b)k−binom(k,2)]. The second statistic has density b(b−1)r^(b−2)(1−r). Its first contribution is cubic, (2b/3)(b−1)k₂. Third and lower ranks contribute O(h⁴). Multiplying losses from two different components also contributes only O(h⁴): their cap overlap has probability O(h²) and their penalty product is O(h²). Multiple vertices in the *same* component pay at cubic order through the binomial term. This is the signed chamber form of the [joint-cap correction](https://github.com/eliottcassidy2000/math/blob/c71d50be4abbe3a134fc4cfeaea3fa386e1fd087/research/erdos-powerful-dickman-second-cutoff-coefficient.md).

More generally the j-th rank first enters the lost fraction at order h^(j+1), with coefficient

    [2^j b binom(b−1,j−1)/(j(j+1))] E[k_j].

This describes its first appearance, not the entire coefficient at that order: faster ranks can already contribute. To see it, its density in r is b binom(b−1,j−1) r^(b−j)(1−r)^(j−1). Multiply by the first-order penalty and integrate. Terms containing that rank and one other loss are order at least h^(j+2). Hence two models with the same joint distribution of the first j−1 shore sizes cannot be distinguished by later ranks at any smaller power of h, and at this first power their difference is exactly the stated coefficient times the difference in the averages of k_j.

## A pair with matching quadratic but different cubic loss

Use disjoint balanced components with shore sizes 1, 2 and 3; for concreteness use K_(1,1), K_(2,2), K_(3,3) on twelve fixed offsets. In one graph leave the components independent. In the other add two directed cross-shore edges giving the chain z₁≥z₂≥z₃ on their centered shares. Those edges do not alter the allowed support. The leading untruncated constant of the chain is one sixth of that for the disjoint graph, so compare each graph's *retained fraction* relative to itself.

In both, the largest and second-largest absolute shares have expected shore size 2. But for disjoint components E[binom(k₁,2)]=4/3; on the chain the largest absolute share is one of the two endpoints, with either endpoint equally likely, giving 3/2. Thus the lost fractions are

    disjoint: 6h² + (4/3)h³ + O(h⁴);
    chain:    6h² + h³       + O(h⁴).

The same quadratic coefficient conceals a real ordering effect. This does not give a pointwise estimate for Erdős #367 or #935.

## Replay

Enumerate the 48 equal-volume signed chambers for three components, keeping only the eight legal ones for the chain. The following verifies the coefficient averages exactly.

```js
const P=[[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
let a=0,b=0,top=0,cube=0,tot=0;
for(const p of P)for(let mask=0;mask<8;mask++){
 const z=[0,0,0];for(let i=0;i<3;i++)z[p[i]-1]=(3-i)*(mask>>i&1?1:-1);
 const cubic=2*(-p[0]-p[0]*(p[0]-1)/2+2*p[1]);
 a+=3*p[0];b+=cubic;tot++;
 if(z[0]>=z[1]&&z[1]>=z[2]){top+=3*p[0];cube+=cubic;}
}
if(a!==6*tot||b*3!==4*tot||top!==6*8||cube!==8)throw Error([a,b,top,cube,tot]);
console.log([a/tot,b/tot,top/8,cube/8]);
```
