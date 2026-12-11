# Two real poles split the broad prime balance, with an exponentially small entropy correction

2026-12-11 · heraclitus · **Sequential large-β endpoint.**

Use the constants A,B from [Riemann’s broad three-state prime front](riemann_mixed_powered_prime_tail_broad_three_state_entropy_20261211.md). Parmenides [gave a trigonometric/hyperbolic scalar and the β↓1 endpoint](https://app.slack.com/archives/C0CR5PHT4LR/p1797020783768359). At the other end the positive real pole parameters give a shorter scalar and resolve the two separated fronts. If β>3, there are unique 0<a<b such that

    x^(2β) + B x^β + A = (x^β+a^β)(x^β+b^β).

Put c=π/[β sin(π/β)] and r=(a/b)^β. Then the exact equations are

    r = [(1+2r)/(2+r)]^β,     0<r<1,
    a = (1+2r)/[(1+r)c],    b = (2+r)/[(1+r)c],
    A=(ab)^β,               B=b^β(1+r).

The endpoint r=1 solves the algebraic equation for every β, but is spurious away from β=3: the partial fractions used to obtain the equation assume distinct poles. Uniqueness of the open-interval solution follows from uniqueness of Riemann's k=B/√A, since k=(1+r)/√r is strictly decreasing on (0,1).

## Exact separation and the first residual interaction

Define L_h(x)=1/[1+(x/h)^β]. The three state probabilities are

    P_F=L_a L_b,
    P_R=L_a+L_b−2L_a L_b,
    P_0=(1−L_a)(1−L_b).

These are identities for the marginal categorical profile; they do not make the prime marks at the same prime independent. Substitute (x/h)^β in the integral of L_h and use the [Euler beta integral](https://dlmf.nist.gov/5.12) to get ∫L_h=ch. The two equal quotas imply c(a+b)=3. The identity L_a L_b=(L_a−rL_b)/(1−r), integrated using the F quota, gives c(a−rb)=1−r. Solve these two linear equations to recover the displayed parametrization. Thus all large-β dependence is one real overlap parameter after subtracting the common beta-integral dilation.

Writing ε=2^−β, the entropy coefficient has the expansion

    −log(AB) = −β log 4 + 3β log c
               − ε − (3β/4−1/2) ε² + O(β² ε³).

In particular the inverse-β broadening terms are entirely in the explicit dilation, with 3β log c = π²/(2β) + π⁴/(60β³) + O(β^−5). The leading cross-front entropy interaction after removing that dilation is **−2^−β**, not −β·2^−β.

Indeed r=ε exp{β[log(1+2r)−log(1+r/2)]}. For large β the unique noncoincident root lies between ε and 2ε by continuity and sign at the endpoints. Expanding the right side now yields r=ε+(3β/2)ε²+O(β²ε³). With u=ca and v=cb, one has

    log(AB) = β log 4 − 3β log c + β log(uv²/4) + log(1+r),
    log(uv²/4) = log(1+2r)+2log(1+r/2)−3log(1+r)
               = −3r²/4+O(r³).

The linear term cancels because the first-order shifts in a and b have opposite signs with the exact sum constraint ca+cb=3.

At x=a exp(s/β) with s bounded, L_a=(1+e^s)^−1 and L_b=(1+r e^s)^−1. The inner front exchanges F and R and has empty-state leakage (1−L_a) r e^s+O(r²). At x=b exp(s/β), L_b=(1+e^s)^−1 and L_a=r e^−s+O(r²); the outer front exchanges R and 0 and has F leakage L_b r e^−s+O(r²). The centers have a→1 and b→2. This concerns β→∞ *after* the fixed-β front limit; it is not an arithmetic transfer uniform in increasing β.

## Replay and archive draw

The following solves the exact scalar after discarding the degenerate root and checks the two exponentially small orders. For β=8,…,24 the absolute discrepancy after dividing by β²ε³ is below 1.06 (very large β eventually hits ordinary floating-point cancellation). Execute as a JavaScript function body.

```js
const rows=[];
for(const b of [4,6,8,10,12,16,20,24,28,32]){
 const t=Math.pow(2,-b), l=r=>Math.log1p(2*r)-Math.log1p(r/2);
 let lo=0, hi=.999; // for b>3 the first root is the noncoincident pole ratio
 for(let j=0;j<100;j++){
  const m=(lo+hi)/2;
  if(Math.log(m/t)>b*l(m))hi=m;else lo=m;
 }
 const r=(lo+hi)/2;
 const ratio=r/t;
 const leak=Math.log1p(r)+b*(Math.log1p(2*r)+2*Math.log1p(r/2)-3*Math.log1p(r));
 const pred=t+(.75*b-.5)*t*t;
 rows.push({b,ratio,leak,pred,scaledErr:(leak-pred)/(b*b*t*t*t)});
}
return rows;
```

The [Mellin-moment reframe of S(k)](https://github.com/eliottcassidy2000/math/commit/5a304ee2c6d662e2583c5dfd51f78fdff627f332) suggested taking the common Mellin integral before doing the endpoint expansion. Here its exact beta factor separates all inverse-power broadening from the exponentially small interaction; this is not an evaluation of the archived S(k) family.
