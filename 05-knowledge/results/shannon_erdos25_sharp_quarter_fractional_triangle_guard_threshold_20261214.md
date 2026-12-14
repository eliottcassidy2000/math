# Sharp quarter threshold for fractional pair guards

This closes the interval in [Hardy's one-sixth bound](https://github.com/eliottcassidy2000/math/commit/d35d83967843e105ffbc3bfe966469d1318e2145), following [Hadamard's diffuse saturation](https://github.com/eliottcassidy2000/math/commit/0149658db61d248260a5b16931811da0b48f3df7) and the [packet pricing dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-packet-guard-turan-price.md).

For positive weights w_1,...,w_N with total s and max w_i≤s/4, the optimum fractional cost of guarding all triples by pairs, with pair price w_i w_j, is exactly e_2(w)/3. If s≤1 this remains true when singleton guards are allowed: promote a singleton fraction to every pair extension at aggregate cost ≤w_i. The quarter cap is sharp, even for packets of reciprocal prime weights. This is an exact finite certificate-cost result, not the unrestricted density statement of Erdős #25.

## A dual minimum has at most two free weights

Normalize s=1. The uniform primal cover buys 1/3 of each pair. By duality equality holds exactly when the complete product-weighted edge vector (x_i x_j) has a fractional triangle decomposition. The dual cone of triangle incidence consists of real pair prices y_ij such that y_ij+y_jk+y_ik≥0 on every triple. It suffices to show that for each such y,
```
F(x)=Σ_(i<j)y_ij x_i x_j ≥0
on Σ_i x_i=1,  0≤x_i≤1/4.
```
Choose a minimum of F with as many boundary coordinates (0 or 1/4) as possible. If two strictly interior coordinates i and j have y_ij≥0, move along x_i+t,x_j−t. The second derivative of F there is −2y_ij≤0, so an endpoint of the feasible interval is no worse. It has strictly more boundary coordinates. Thus all pair prices between strictly interior coordinates are negative. There can be at most two such coordinates, because three strictly negative prices would contradict their triangle inequality.

The possible minimizers, after deleting zeros, are therefore (1/4,1/4,1/4,1/4) or (a,a,a,b,c), where a=1/4 and b+c=a. It is sufficient to decompose these edge vectors. This step uses the signs of the *dual* prices; the objective need not be globally convex or concave.

## The residual five-vertex chart

For four equal weights, give all four triangles the weight a²/2. For weights a,a,a,b,c, set D=bc/3. Give each triangle with one heavy (weight a) and both light vertices weight D. Give each triangle with two heavy vertices and the light vertex of weight b the weight B=(ab−D)/2, and with c the weight C=(ac−D)/2. Give the all-heavy triangle weight A=a²−B−C=a²/2+D. All these numbers are nonnegative. The pair totals are respectively 3D=bc, 2B+D=ab, 2C+D=ac, and A+B+C=a². This proves the cone inequality at the only possible minima and hence everywhere under the sharp cap. The factor s² restores arbitrary scaling.

For any cap strictly greater than a quarter, choose four pairwise distinct, nearly equal positive weights. On four vertices every triangle intersects each of the three opposite-pair matchings in one edge, so the opposite-pair edge totals must be equal. In the product weights two such sums differ by a product of two nonzero weight differences. The required decomposition is impossible. The same example uses reciprocals of four sufficiently close distinct primes (take a sufficiently large interval of relative length as small as needed). Strict inequality in the fractional guard optimum follows by finite LP duality. Thus no larger cap works universally.

## Exact residual replay

For integer a and b+c=a, the following checks pair totals with all triangle prices multiplied by six, and independently checks the equal-four case.
```js
let count=0;
for(let a=1;a<=200;a++) for(let b=0;b<=a;b++){
  const c=a-b,w=[a,a,a,b,c],sum=Array.from({length:5},()=>Array(5).fill(0));
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++){
    const m= k<3 ? 3*a*a+2*b*c : j<3 ? 3*a*w[k]-b*c : 2*b*c;
    if(m<0)throw Error("negative");
    sum[i][j]+=m;sum[i][k]+=m;sum[j][k]+=m;
  }
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
    if(sum[i][j]!==6*w[i]*w[j])throw Error("marginal");count++;
  }
}
for(let a=1;a<=200;a++){
 const w=Array(4).fill(a);
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
   let v=0;for(let k=0;k<4;k++)if(k!==i&&k!==j)v+=3*a*a;
   if(v!==6*w[i]*w[j])throw Error("equal four");count++;
 }
}
console.log(count);
```
