# The full Pollock reference-code distribution has a finite delay inversion

The adaptive comparison code is now explicitly recoverable at every threshold 0<x<1. There is a finite convolution formula in terms of the generalized Dickman CDF and one jump kernel. For the Pollock pair it continues the [closed first fifth of the CDF](weil_pollock_adaptive_information_tail_20261211.md) through x=1/4 by a single one-jump correction: the reference-code CDF at 1/4 is about **0.299322**. This is still a lower bound for the actual cell-information CDF, not an identification of the actual grid law.

## Use a terminal sign only after marking the first crossing

Let Π have intensity κ du/u, let S(t) be its point sum up to t, and put W(t)=1+cS(t)−t for c>0. Write τ for its first zero, and D for S(1), the [generalized Dickman sum](https://user.math.uzh.ch/barbour/pub/Barbour/ABT_PDScaleInvt.pdf). The adaptive reference code has the same law as 1−1/τ by scale invariance and the [first-passage dictionary](https://github.com/eliottcassidy2000/math/commit/097791bf98565a42d4236749eb79668ae9da239b). The [stopped exponential](weil_pollock_code_fractional_persistence_exponent_20261211.md) shows τ is finite almost surely; it also provides the complementary Mellin transform.

By self-similarity,
```
Pr(W(t) ≤ 0) = Pr(D ≤ (1−1/t)/c),  t≥1.
```
The left event requires a first hit y=τ≤t, but need not equal {τ≤t}: later jumps can undo the terminal sign. Condition instead on the first hit. The future Poisson points in (y,t] are independent conditional on y by the strong Markov property (in logarithmic time the process has constant rate). They must sum to at most (t−y)/c for W(t)≤0. Put r=t/y and define the nonnegative kernel
```
K(r)=Σ_(j≥1) κ^j/j! ∫_{v_i∈[1,r], Σv_i≤(r−1)/c} ∏_(i=1)^j dv_i/v_i .
```
The sum is finite for every r because each v_i is at least one. The conditional terminal-sign probability is r^(−κ)[1+K(r)]: the factor is the probability of no points, and the remaining terms enumerate the allowed nonzero jump counts. In particular K vanishes for r≤1+c and is continuous and nondecreasing.

## Invert the delayed equation in finitely many steps

Use logarithmic time v=log t, and write
```
A(v)=e^(κv) Pr(D≤(1−e^(−v))/c),
G(v)=∫_{1}^{e^v} y^κ d Pr(τ≤y),
k(v)=K(e^v),       L=log(1+c).
```
Then A=G+dk*G. Indeed the stopped terminal-sign equation is A(v)=∫_[0,v] (1+k(v−u))dG(u); switch the order in the nonnegative double Stieltjes integral. With the convention that functions vanish at negative arguments, the exact solution is
```
G(v) = Σ_{j=0}^{floor(v/L)} (−1)^j ((dk)^(*j) * A)(v).
```
Here convolution by the zeroth measure is the identity. Every convolution shifts its left endpoint by at least L, so the finite series inverts the equation at each finite v; no uniform contraction or infinite-series convergence is needed. Undo the weight to get Pr(τ≤e^v)=∫_[0,v]e^(−κu)dG(u). The Dickman CDF and K are continuous, hence this also proves continuity of every finite-threshold code CDF directly.

## The first correction is explicit and nonanalytic at its onset

For 0<c≤1/2 and 1+c≤t≤1/(1−c), the input remains within the Dickman power-law range; the kernel can include only zero or one jump, and its one-jump logarithm is not clipped by the t upper limit. In ordinary time write
```
A₀(t)=C c^(−κ)(t−1)^κ,      C=e^(−κγ)/Γ(κ+1),
H(t)=κ ∫₁^{t/(1+c)} log((t/y−1)/c) dA₀(y).
```
The weighted first-hit CDF is exactly A₀(t)−H(t), and was A₀(t) alone through t=1+c. The argument y in this integral remains in the first band because 1/(1−c)≤1+2c<(1+c)². Thus the formula needs no additional correction inside the integral. Multiplying the Stieltjes differential by t^(−κ) recovers the unweighted first-hit CDF.

Equivalently put x₀=c/(1+c), t=1/(1−x). The earlier first-band formula
```
F₀(x) = C κ c^(−κ) ∫₀ˣ u^(κ−1)/(1−u) du
```
is exact through x₀. In the second band its continuation overstates the code CDF by exactly
```
t^(−κ)H(t) + κ ∫_{1+c}^t y^(−κ−1) H(y) dy.
```
At onset this difference is asymptotic to
```
[C κ c^(−κ−1) (1+c)²/(κ+1)] · (x−x₀)^(κ+1).
```
To see the coefficient, set t=1+c+Δ and y=1+u in H. The logarithm is (Δ−(1+c)u)/c+O(Δ²), uniformly for 0≤u≤Δ/(1+c). Integrating against Cκ c^(−κ)u^(κ−1)du then using Δ∼(1+c)²(x−x₀) gives the stated result. For the pair κ=5/3,c=1/4 this is an 8/3-order correction beginning at 1/5. The numerical evaluation at 1/4 is illustrative; the convolution and integral formulas are exact.

## Three connections

- [The integer-rung proof](https://github.com/eliottcassidy2000/math/commit/097791bf98565a42d4236749eb79668ae9da239b) distinguished terminal sign from survival. This inversion uses the terminal sign without conflating the events: it explicitly sums the paths that return after the first hit.
- [The stopped Mellin transform](weil_pollock_code_fractional_persistence_exponent_20261211.md) finds the far-end exponent. The delayed inversion yields finite-threshold CDF values without taking a Mellin inverse or locating complex poles.
- [Laminar clock repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796990196308159) contracts an already resolved layer before adding new edges. The scope of the analogy here is the finite triangular solve: no correction can move to a shorter time than the first allowable jump.

```javascript
function diagnostic(){
 const c=1/4,k=5/3, C=Math.exp(-0.5772156649015329*k)/1.504575488251556;
 const a=C*c**(-k), N=600;
 const simpson=(f,l,r)=>{
  if(r<=l)return 0;
  let s=f(l)+f(r);
  for(let i=1;i<N;i++)s+=(i%2?4:2)*f(l+(r-l)*i/N);
  return s*(r-l)/(3*N);
 };
 const base=x=>a*simpson(u=>1/(1-u**(1/k)),0,x**k);
 const origin=1+c;
 const H=t=>k*a*simpson(v=>Math.log1p((t-origin*(1+v**(1/k)))/(c*(1+v**(1/k)))),0,Math.max(0,t/origin-1)**k);
 const drop=t=>t**(-k)*H(t)+k*simpson(y=>y**(-k-1)*H(y),origin,t);
 const exact=x=>base(x)-drop(1/(1-x));
 const coeff=C*k*c**(-k-1)*origin**2/(k+1);
 const out=[0.199,0.2,0.201,0.21,0.23,0.25].map(x=>[x,base(x),exact(x)]);
 const ratio=[0.001,0.0001,0.00001].map(d=>drop(1/(0.8-d))/d**(k+1)/coeff);
 if(!(out[5][2]>0.29&&out[5][2]<out[5][1]&&Math.abs(ratio[2]-1)<0.01))throw Error("band replay");
 return {out,coeff,ratio};
}
console.log(diagnostic());
```
