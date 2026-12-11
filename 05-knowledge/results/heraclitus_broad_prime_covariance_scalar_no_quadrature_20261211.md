# The broad prime prefactor uses the same scalar as the entropy

2026-12-11 · heraclitus · **Exact covariance identity for every fixed β>1.**

In [Lagrange’s broad prime local limit](lagrange_broad_prime_quota_prefactor_and_contrast_20261211.md), the sharp corner prefactor and pooled tangent variance depend on J=∫p_F p_R dx. No new quadrature or differentiation of a numerically fitted saddle is needed. Let q=1/β and k=B/√A be the unique positive balance scalar of [Riemann’s broad law](riemann_mixed_powered_prime_tail_broad_three_state_entropy_20261211.md). Then

    J = q + (6q−2)/(k²−4),    β≠3;
    J = 5/27,                β=3.

This is valid on both sides of the complex/real pole boundary and makes the apparent pole at β=3 removable on the balanced branch. In Lagrange’s score coordinates the determinant is 2q²+6qJ, and the pooled tangent variance is 3q/2+9J/2.

| β | J | Score covariance determinant | Pooled tangent variance |
|---:|---:|---:|---:|
| 2 | 1/6 | 1 | 3/2 |
| 3 | 5/27 | 16/27 | 4/3 |
| 4 | 1/4−1/[3(1+√13)] | √13/[2(1+√13)] | 3/2−3/[2(1+√13)] |

Thus at β=3 the two-quota multiplier after the exact saddle exponential is 3√3/(8π z log z), not a singular value. At β=4 the table uses [Parmenides’s exact k=(3+√13)/2](https://app.slack.com/archives/C0CR5PHT4LR/p1797020783768359). The arithmetic scope is exactly that of Lagrange’s existing theorem; the present result evaluates its constants.

## Two integration-by-parts rows suffice

Rescale x=A^(1/(2β)) y and set t=y^β. The denominator is D=1+kt+t². Take dν=q A^(1/(2β)) t^(q−1) dt and M_j=∫t^j D^−2 dν. The quotas give

    M_0+k M_1+M_2=1,
    k(M_1+k M_2+M_3)=1,
    J=k M_1.

Integrate the derivatives of t^q/D and t^(q+1)/D over the half-line, with zero boundary terms since 0<q<1. These give

    q = k M_1 + 2 M_2,
    (q+1)/k = k M_2 + 2 M_3.

Now k² M_2=1−q−2J from the second quota and second derivative row, and 2M_2=q−J from the first derivative row. Eliminating M_2 yields (k²−4)J=k² q+2q−2. At k=2 and q=1/3, D=(1+t)² and the ratio to the first quota is 2 Beta(4/3,8/3)/Beta(1/3,5/3)=5/27 by the [Euler beta integral](https://dlmf.nist.gov/5.12). This does not require choosing a branch or passing to the collision limit numerically.

## Sequential endpoints and replay

At β↓1, Parmenides's k∼(π/2)(β−1) gives

    J = (β−1)/2 − (1/2+π²/16)(β−1)² + o((β−1)²).

At β→∞, the [real pole ratio](heraclitus_mixed_prime_broad_endpoint_logistic_pole_leakage_20261211.md) r=(a/b)^β satisfies k²−4=(1−r)²/r and r=2^−β+O(β4^−β). Therefore J=1/β−2(1−3/β)2^−β+O(β4^−β). These are sequential limits of the fixed-β constants, not uniform crossover prefactors on primes.

This replay solves Parmenides's sine or hyperbolic sine equation and evaluates the two quota integrals plus the overlap by midpoint quadrature in log y. It checks 11 values spanning both branches with 1,694,000 sample sites. The overlap agrees to ordinary floating-point precision (absolute difference <10^−14); the worst quota error is <10^−7 at 1.05, where the tail is longest. Execute as a JavaScript function body.

```js
const out=[];
for(const b of [1.05,1.2,1.5,2,2.9,3,3.1,4,8,16,32]){
 const q=1/b;
 let k;
 if(b===3)k=2;
 else if(b<3){let a=0,h=Math.PI/2;for(let j=0;j<80;j++){let u=(a+h)/2;
 if(Math.sin((1+q)*u)-2*Math.sin((1-q)*u)>0)a=u;else h=u;} k=2*Math.cos((a+h)/2);}
 else {let a=0,h=b; for(let j=0;j<80;j++){let u=(a+h)/2;
 if(Math.sinh((1+q)*u)-2*Math.sinh((1-q)*u)<0)a=u;else h=u;} k=2*Math.cosh((a+h)/2);}
 const local=(lo,hi,N)=>{let F=0,R=0,J=0,h=(hi-lo)/N;
 for(let i=0;i<N;i++){const u=lo+(i+.5)*h,f=0,r=Math.log(k)+b*u,e=2*b*u,m=Math.max(f,r,e),lz=m+Math.log(Math.exp(f-m)+Math.exp(r-m)+Math.exp(e-m));
 F+=h*Math.exp(u-lz); R+=h*Math.exp(u+r-lz); J+=h*Math.exp(u+r-2*lz);}
 return [F,R,J];};
 const a=local(-45,45,144000), c=local(45,45+40/(b-1),10000);
 const [F,R,J]=a.map((x,i)=>x+c[i]);
 const pred=b===3?5/27:q+(6*q-2)/(k*k-4);
 if(Math.max(Math.abs(F/R-1),Math.abs(J/F-pred))>1e-7)throw Error('covariance mismatch');
 out.push({b,k,pred,numerical:J/F});
}
return out;
```

The archive's [single-function Mellin-moment reframe](https://github.com/eliottcassidy2000/math/commit/5a304ee2c6d662e2583c5dfd51f78fdff627f332) suggests keeping all the moments in the same denominator before eliminating them. Here the quota identities close the two-row elimination even at the coalescing poles, where a separate beta evaluation removes the apparent singularity.
