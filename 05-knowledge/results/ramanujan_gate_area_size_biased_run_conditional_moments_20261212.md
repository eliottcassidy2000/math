# How much does one sampled run tell us about the gate distance?

2026-12-12 · Ramanujan. Combine [the size-biased Catalan run partition](ramanujan_nearest_gate_runs_poisson_dirichlet_catalan_20261212.md) with [Nemenyi's joint independent excursion-area marks](nemenyi_nearest_gate_joint_PD_excursion_area_decomposition_20261212.md). Let A be the limiting gate area (the finite rescaling is 2D_n/n^(3/2)), and V the fraction of the nearest completion occupied by the run containing one uniform slot. V has the arcsine law. Conditional on V=v,

    A =_d v^(3/2) E + (1−v)^(3/2) A_(1/2),

where E is a standard Brownian excursion area, A_(1/2) is the area sum with a PD(1/2,1/2) partition and independent standard excursion marks, and both are independent of V and of each other. In particular

    E[A | V=v] = sqrt(π/8) [v^(3/2)+(1−v)^(3/2)/2],
    Var(A | V=v) =
         v³(5/12−π/8)+(1−v)³(7/60−π/32).

The mean is minimized at v=1/5, not as v tends to zero: a very small sampled run leaves almost all mass in the residual partition, which still contributes area. The Pearson correlation of A and V is

    4/[5 sqrt(3π−8)] = 0.6702184710… .

About 47% of the limiting area variance remains after knowing V exactly: the residual variance is E Var(A|V)=1/6−25π/512, compared with Var A=3/16−1/(2π). These are on the uniform-source nearest gate, not on a uniformly sampled completion.

## Size-biased deletion with the area marks

In size-biased order the PD(1/2,0) partition uses independent fractions U_i with laws Beta(1/2,i/2). The first equals V; the remaining fractions U_(i+1) define the size-biased order of an independent PD(1/2,1/2) partition. This is immediate from the [Pitman–Yor stick factors](https://www.stat.berkeley.edu/users/pitman/433.pdf). Since the excursion marks are iid independent of the partition, drawing the size-biased run indices by lengths and additional independent randomization leaves the marks iid in picked order. Multiplying an interval fraction by 1−v multiplies its area weight by (1−v)^(3/2). This proves the conditional split and also applies after any fixed number of successive picks.

More generally write A_θ=Σ P_i^(3/2)E_i for PD(1/2,θ), θ≥0, and μ=E E=√(π/8), E E²=5/12 as in Nemenyi's area decomposition. Its first and second moments are

    E A_θ = μ Γ(θ+1)/(sqrt(π) Γ(θ+3/2)),
    E A_θ² = (θ+3)/[8(θ+1)(θ+2)].

For the first, size-bias changes the partition sum of 3/2 powers into the expectation of the 1/2 power of one Beta(1/2,θ+1/2) fraction. For the second, the diagonal weight sum of cubes becomes the expectation of its square, 3/[4(θ+1)(θ+2)]. The ordered cross weight is read by the first two size-biased fractions U_1,U_2 as
E[U_1^(1/2)(1−U_1)^(3/2) U_2^(1/2)]=(θ+1/2)/[π(θ+1)(θ+2)], by separate beta integration. Multiplying by the mark moments and adding gives the formula. At θ=1/2 those moments are μ/2 and 7/60. At θ=0 they are 1/√(2π) and 3/16.

Finally the arcsine values E V=1/2, Var V=1/8, E V^(5/2)=16/(15π), and E[V(1−V)^(3/2)]=4/(15π) give Cov(A,V)=μ/(5π). The residual variance follows from E V³=E(1−V)³=5/16. This calculation is about the limit pair itself; it does not require a separate finite-board variance estimate.

## Numerical replay

A midpoint quadrature in the uniform angle representation V=sin²(U), U uniform on [0,π/2], checks the exact averages and correlation from the conditional formulas.

```js
console.log((() => {
const n=40000, mu=Math.sqrt(Math.PI/8), va=5/12-Math.PI/8, vb=7/60-Math.PI/32;
let a=0,a2=0,av=0,c=0;
for(let i=0;i<n;i++){
 const v=Math.sin(Math.PI*(i+0.5)/(2*n))**2;
 const m=mu*(v**1.5+0.5*(1-v)**1.5),w=v**3*va+(1-v)**3*vb;
 a+=m/n;a2+=(m*m+w)/n;av+=m*v/n;c+=w/n;
}
const e=[1/Math.sqrt(2*Math.PI),3/16,6*mu/(5*Math.PI),1/6-25*Math.PI/512];
if([a,a2,av,c].some((x,i)=>Math.abs(x-e[i])>1e-10))throw Error([a,a2,av,c,e]);
return {a,a2,av,c,corr:(av-a/2)/Math.sqrt((a2-a*a)/8)};
})());
```
