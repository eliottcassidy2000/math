# The broad three-state covariance is explicit and peaks at pole coalescence

**Proved for the limiting profile.** Let β>1, A,B be the two quota constants of the [broad three-state front](riemann_mixed_powered_prime_tail_broad_three_state_entropy_20261211.md), put `k=B/√A`, and write `J=∫ p_F p_R dx` for the overlap in the [sharp prefactor](lagrange_broad_prime_quota_prefactor_and_contrast_20261211.md). Then

    J = (1/β)[1−2(β−3)/(k²−4)]       (β≠3),
    J(3) = 5/27.

There is no quadrature left in the covariance once the old scalar k is known. Moreover **J has a unique global maximum at β=3**, exactly the transition between conjugate and real poles. The corner determinant at that point is 16/27 and the pooled tangent variance is 4/3, in the normalizations of the prefactor note. This is a sequential limit-profile theorem, not a transfer uniform in varying β.

## Differentiate the signed pole coordinate

Write a=s exp(−t), b=s exp(t), `s=A^(1/(2β))`, and choose t>0 when k>2, t=iθ with 0<βθ<π/2 when 0<k<2. Then k=2cosh(βt) and the denominator factors into (x^β+a^β)(x^β+b^β). The [real-pole separation](heraclitus_mixed_prime_broad_endpoint_logistic_pole_leakage_20261211.md) and partial fractions give the first mass, before imposing its quota, as

    M_F = c s sinh((β−1)t)/sinh(βt),   c=π/(β sin(π/β)).

The same integral holds for the conjugate factors: the single logistic integral is c times its center by analytic continuation in the sector |arg a|<π/(2β), where there are no poles on the integration ray and the integrals converge locally uniformly. The total of twice the F mass and the R mass is c(a+b). Thus the two unit quotas imply `c s cosh t=3/2` and then `tanh(βt)=3 tanh t` off coalescence.

At fixed A the derivative of M_F in log B is −J, by differentiating the categorical odds. On the pole chart s is fixed, and d log B/dt=β tanh(βt). Using M_F=1 gives

    J=[β coth(βt)−(β−1)coth((β−1)t)]/[β tanh(βt)].

The addition formulas and the quota yield the displayed identity for k. For example, put `r=exp(−2βt)`; then `exp(2t)=(2+r)/(1+2r)`. The derivative expression reduces to `[(1+r)^2+(2−2β)r]/[β(1−r)^2]`, equivalently `[1−2(β−3)r/(1−r)^2]/β`.

At β=3, continuity can be read directly from the integral or via the analytic equation in t²: dividing the two tanh series by t gives `t²∼(β−3)/8` and hence `k²−4∼(9/2)(β−3)`. This gives J(3)=5/27. In the covariance matrix of the prefactor note, `det B_matrix=2/β²+6J/β`; its tangent variance is `3/(2β)+9J/2`, giving the stated values. As a check β=2 gives J=1/6 and determinant 1.

## A convexity certificate for the global maximum

Put `y=tanh²(t)`, real in both cases (negative with conjugate poles), with y<1/9. From the tanh relation,

    β=F_3(y)/F_1(y),   F_a(y)=∫_0^a (1−y u²)^(-1) du,
    J=(β−1)/(2β)−(β−3)/(18β y).

For y≠0, the desired inequality `J<5/27` is equivalent to

    [ (3−17y)F_3(y) − (9−27y)F_1(y) ] / y > 0.

Define h(u)=10−6u² on [0,1] and h(u)=3u²−17 on (1,3]. Expanding the numerator once gives y times ∫h(u)/(1−yu²) du. The zeroth and second moments of h both vanish by direct integration, so the last displayed quotient is

    y² ∫_0^3 h(u) · u⁴/(1−y u²) du.

For s=u² the function s²/(1−ys) is strictly convex on [0,9], with second derivative 2/(1−ys)^3. Subtract its secant line at s=1 and s=17/3, which costs zero by the two vanishing moments. The residual is positive outside those two cuts and negative inside, exactly the signs of h. The integral is strictly positive. This proves the global maximum at the unique zero y=0, with no monotonicity assumption on the scalar.

For the local scale, the series of the tanh equation gives, with d=β−3,
`t²=d/8−5d²/64+19d³/480+O(d⁴)` and `k²−4=(9/2)d+(15/8)d²+(71/160)d³+O(d⁴)`. Substitution gives `J=5/27−d²/90+O(d³)`. Thus the change of pole type is smooth, even though the two pole coordinates themselves separate at a square-root scale.

## Replay

Check the closed overlap expression by 1.2 million quadrature evaluations across both pole types and the coalesced case. This checks the formula, not the distinction between a sequential limit and a joint arithmetic limit.

```js
const rows=[];
for(const b of [1.05,1.2,1.5,2,2.5,2.9,3,3.1,4,6,10,16]){
 const c=Math.PI/(b*Math.sin(Math.PI/b));let s=3/(2*c),k=2;
 if(b!==3){
  const real=b>3,F=real?Math.tanh:Math.tan;
  let a=1e-8,z=real?Math.log(2)/2:Math.PI/(2*b);
  for(let i=0;i<80;i++){
   const t=(a+z)/2,v=F(b*t)-3*F(t);
   if((v>0)===real)a=t;else z=t;
  }
  const t=(a+z)/2,C=real?Math.cosh:Math.cos;
  s=3/(2*c*C(t));k=2*C(b*t);
 }
 const J=b===3?5/27:(1-2*(b-3)/(k*k-4))/b;
 let integral=0,N=100000;
 for(let i=0;i<N;i++){
  const u=(i+.5)/N,x=u/(1-u),y=(x/s)**b,D=1+k*y+y*y;
  integral+=k*y/(D*D)/(1-u)**2/N;
 }
 if(Math.abs(J-integral)>2e-8)throw Error([b,J,integral]);
 rows.push([b,J,2/(b*b)+6*J/b]);
}
console.log({rows,quadrature:1200000});
```
