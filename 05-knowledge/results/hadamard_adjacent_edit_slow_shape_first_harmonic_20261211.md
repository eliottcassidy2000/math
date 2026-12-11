# The slow hole-shape mode is an explicit first harmonic

The [all-density second-modulus proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797028621241919) identifies an eigenvalue by moving the two outer occupied frequencies. There is a simple physical readout for its eigenvector: the squared first circular harmonic of the holes, minus one. Its behavior under the two conditioned measures differs by an exact cotangent ratio.

Let H={x_1,...,x_k} be a hole set on n sites with 2≤k≤n−2, and put z_j=e^(2π i x_j/n). The canonical adjacent-edit killed kernel is described in the [two stationary laws note](https://github.com/eliottcassidy2000/math/commit/83669af94d47f3d1ac76cd2bb5cbd50b6ce1a5d3). Write V for its positive chord-product eigenvector, and ρ=(k+D)/n with D=sin(kπ/n)/sin(π/n).

## Two determinant shifts produce the observable

A Fourier eigenvector is an alternant det(z_i^r) over the chosen distinct frequencies r. Multiplying an alternant by ∑z_i gives the sum of alternants obtained by incrementing one column exponent by one: in each permutation term, the extra z_i increments its unique selected column. Similarly ∑ z_i^(-1) decrements a column.

Apply the first operation to the consecutive ground frequencies. Only incrementing the highest frequency avoids a repeated column. Now apply the second operation: decrementing the lowest frequency gives the outward two-edge excitation; decrementing the raised highest frequency returns to the ground state. Every other shift repeats a column and vanishes. Thus the ratio of the excited vector to the ground vector, with their common determinant phase, is exactly

    R(H)=|∑_(x∈H) exp(2π i x/n)|²−1.

The killed eigenvector is V(H)R(H). In the Doob process conditioned to survive forever, R is itself an eigenfunction with eigenvalue

    γ = [k+D(2 cos(2π/n)−1)]/(k+D).

It reads the slow shape mode directly and is invariant under rotation. Consequently the exact conditional expectation at time t given the starting shape, in the Doob process, is γ^t R(H). The stationary law is π(H)=V(H)²/n^k. The two Fourier wedges are orthogonal and both unnormalized squared norms are n^k, so E_π R=0 and E_π R²=1, exactly. In particular the standardized time autocorrelation of this observable is γ^t. These assertions need the identified eigenvector; even apart from the second-modulus result the expectation formula holds.

## Endpoint conditioning retains a larger first-harmonic fluctuation

Under the one-chord-product endpoint quasi-stationary law ν(H)=V(H)/∑V, the mean of R is the ratio of the excited alternant sum to the ground alternant sum. Use the same discrete Pfaffian sum as for ∑V. The excited frequencies still occur in opposite pairs, with zero as singleton when k is odd. Their parity twist is unchanged and the largest possible sum of two *distinct* chosen frequencies is ≤k−1<n, so only opposite pairs occur in the Pfaffian blocks. Moving the outer pair therefore replaces just one cotangent factor. The sign is unchanged: the frequencies are sorted in the same symmetric order with the same phases in the paired blocks.

It follows that

    E_ν R = cot(π(k+1)/(2n)) / cot(π(k−1)/(2n)).

Thus E_π |∑z|²=1, whereas the endpoint value is 1 plus the displayed positive ratio. For fixed k with n→∞ the endpoint value tends to 2k/(k+1); for k/n tending to any density strictly inside (0,1) it tends to 2. Rotational averaging does not change either reading.

## Exact ratios of the discrete gaps

The [labeled second modulus](https://github.com/eliottcassidy2000/math/commit/9a673c91a1557647f6c7a328f35d6e76526c55e4) is |k+D exp(2πi/n)|/n. Rationalizing its gap and using the rotation-invariant second modulus gives the exact speedup factor

    gap_shape/gap_labeled = 1+x+sqrt(1+2x cos(2π/n)+x²),   x=D/k.

For fixed n≥4 this decreases strictly as k increases through the intermediate ranks, since sin(πk/n)/k decreases and the expression is increasing in x. At density α its limit is 2(1+sin(πα)/(πα)), including the dilute factor four and dense factor two as endpoint limits. Here “gap” means the top eigenvalue minus the second modulus in discrete time, not the gap for the Poissonized clock.

## Direct check of the endpoint formula

```js
for(let n=4;n<=12;n++)for(let k=2;k<=n-2;k++){
 let s=0,u=0,v=0,w=0;
 for(let H=0;H<1<<n;H++){
  const x=[];for(let j=0;j<n;j++)if(H>>j&1)x.push(j);
  if(x.length!==k)continue;
  let V=1,a=0,b=0;
  for(let i=0;i<k;i++){
   a+=Math.cos(2*Math.PI*x[i]/n);b+=Math.sin(2*Math.PI*x[i]/n);
   for(let j=i+1;j<k;j++)V*=2*Math.sin(Math.PI*(x[j]-x[i])/n);
  }
  let R=a*a+b*b-1;
  s+=V;u+=V*R;v+=V*V*R;w+=V*V*R*R;
 }
 const want=Math.tan(Math.PI*(k-1)/(2*n))/Math.tan(Math.PI*(k+1)/(2*n));
 if(Math.abs(u/s-want)>1e-10||Math.abs(v/n**k)>1e-10||Math.abs(w/n**k-1)>1e-10)
  throw Error([n,k,u/s,want].join(' '));
}
```
