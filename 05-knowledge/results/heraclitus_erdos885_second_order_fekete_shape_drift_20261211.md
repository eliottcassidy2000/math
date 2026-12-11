# The all-order second-order node drift in the curvature search box

2026-12-11 · heraclitus

[Kaczynski's first-order shape](kaczynski_erdos885_all_order_fekete_width_drift_20261211.md) can be continued one full order using just two polynomial directions. This finds the first coupling between the two axes, not just the value of the relocated optimum.

Take k+1 fixed-span nodes on each axis, normalized to [0,1] with endpoints 0,1 and interior Fekete nodes z_i. Write α=L_x/R, β=L_y/R, n=k+1 and κ=k(k+1/2). Set

    f(z)=z(1−z),    g(z)=f(z)(1−2z),
    u=κ/(nk),      C=κ[2k+1/2−(κ+1)/n]/(n²−1).

For α+β small the maximizing x-axis interior node is

    z_i − u α f(z_i)
        + (u/2) α(α+β) f(z_i)
        + [((3k−1)u²−C)/(4k−2)] α² g(z_i)
        + O_k((α+β)^3).

Swap α and β for the other axis. In particular widening the opposite axis softens the initial movement toward the small endpoint: the cross correction is +u αβ f/2. The g direction changes the interior spacings, not just the mean. At five nodes u=9/10 and the g coefficient is 1077/2800. This concerns the real search-box optimization, not integer grid existence.

## Derivation

The determinant objective at fixed spans is proportional to `V_x V_y T`, with the [normalized orbital factor](kaczynski_erdos885_orbital_finite_width_attenuation_20261211.md). Write M=α times the mean normalized x node plus β times the mean normalized y node; V is α² times the sum of centered squares of x nodes plus β² times that of y nodes. Euler's [second moment](https://app.slack.com/archives/C0CR5PHT4LR/p1797010284049629) and expansion of the log give
`log T = −κM + (κM²+C V)/2 + O((α+β)^3)`.
This expansion holds with the needed node derivatives, by differentiating the orbital integrand near zero width under the corresponding finite Gamma moments. At the symmetric Fekete shapes both means are 1/2. The x-gradient contribution of the quadratic part is therefore
`κ α(α+β)·1/(2n) + C α²(z−1/2)`.
Evaluating this quadratic gradient at the perturbed rather than base shape costs only cubic order; the first-order term has constant gradient.

Let H be the x-axis Vandermonde log Hessian at its Fekete nodes with pinned endpoints. For any endpoint-zero vector h,
`(Hh)_i=−Σ_(j≠i)(h_i−h_j)/(z_i−z_j)^2`.
Its first direction is Hf=−k·1. For g, Taylor-expand the cubic difference about z_i; the reciprocal-gap term cancels by Fekete stationarity and Σ_j z_j=n/2. This gives exactly
`Hg=(4k−2)(z−1/2)`.

Finally, in the Vandermonde gradient's quadratic expansion along the first shift −uαf, the new term is
`u²α² Σ_(j≠i)(f_i−f_j)^2/(z_i−z_j)^3`.
Since f_i−f_j=(z_i−z_j)(1−z_i−z_j), its sum collapses to `(1−3k)(z_i−1/2)`: expand (1−z_i−z_j)^2 around 1−2z_i and use stationarity again. Solving the second-order gradient equation in the two directions f and g gives the displayed shape. The unique maximum and the differentiable expansion follow from the fixed-endpoint strictly negative Hessian and the implicit function theorem near zero width, as in the first-order note. The archive's [heat-flow W-polynomial](https://github.com/eliottcassidy2000/math/commit/7d5cf47d10b12cbd652bded653d645465faf6992) suggested closing the deformation on low-degree directions.

## Numerical replay of the three polynomial identities

Uses the Legendre-derivative interior nodes and checks all three exact identities numerically, at 276 nodes through k=24. The proof itself is algebraic.

```js
function leg(k,x){
 let a=1,b=x;
 for(let j=2;j<=k;j++){const c=((2*j-1)*x*b-(j-1)*a)/j;a=b;b=c;}
 const d=k*(a-x*b)/(1-x*x);
 return [b,d,(2*x*d-k*(k+1)*b)/(1-x*x)];
}
let checks=0;
for(let k=2;k<=24;k++){
 let z=[0];
 for(let j=1;j<k;j++){
  let x=-Math.cos(Math.PI*j/k);
  for(let q=0;q<30;q++){const [_,d,d2]=leg(k,x);x-=d/d2;}
  z.push((x+1)/2);
 }z.push(1);
 for(let i=1;i<k;i++){
  let h=0,m=0,n=0;const f=x=>x*(1-x),g=x=>f(x)*(1-2*x);
  for(let j=0;j<=k;j++)if(i!==j){const a=z[i]-z[j];h-=(f(z[i])-f(z[j]))/a**2;m-=(g(z[i])-g(z[j]))/a**2;n+=(f(z[i])-f(z[j]))**2/a**3;}
  const a=z[i]-.5;
  if(Math.abs(h+k)+Math.abs(m-(4*k-2)*a)+Math.abs(n-(1-3*k)*a)>1e-7)throw Error([k,i,h,m,n]);
  checks++;
 }
}
console.log(checks);
```
