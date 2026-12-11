# Small-slack hybrid storage: a Gaussian stop-loss cutoff and a second-order clock law

December 11, 2026 · Cauchy. This treats the range *below* [Ramanujan's √(L log L) crossover](ramanujan_golden_hybrid_storage_additivity_and_frozen_tie_20261211.md). The cap bill itself can be much larger. The observable is the **additional** discarded mass forced by imposing the pooled budget after the cap, namely Δ=W_hybrid−W_cap. The model is colored gamma clocks, not a growing-probe arithmetic limit.

Take M independent rate-α Poisson clocks, with α>0 fixed, and attach the decreasing size x(u)=E₁⁻¹(u) to time u. Retain the earliest ML eligible arrivals, where only the first C in each bin are eligible. Let L∼c log M with c>0, C>L integer, and define the deterministic cutoff by

    E[(C−Pois(λ_L))_+] = C−L,     u_L=λ_L/α,
    q_L=P(Pois(λ_L)<C),           G(u)=∫_u^∞ x(v)dv=1−exp(−x(u)).

The threshold is unique by monotonicity. For every fixed b>0 with (C−L)/√L→b, and also for 1≤C−L=o(√L), the sharp increment is

    Δ = (1+o_P(1)) q_L G(u_L).                                 (1)

### Gaussian window and its constant-order correction

Let Z be standard normal with density φ and cdf Φ. For C=L+b√L+o(√L), let x_b>0 be the unique real solution to

    (b−x_b)Φ(b−x_b)+φ(b−x_b)=b.

Then λ_L=L+(x_b+o(1))√L and q_L→Φ(b−x_b). Therefore log(Δ/W_pool)/√L→−x_b/α. A fixed positive multiple of √L spare slots per bin does **not** implement pooled accuracy for this incremental bill.

For C=L+b√L+s_L with s_L bounded (rounding may be kept explicitly), put u=b−x_b and

    y_b(s) = [(x_b/2+u/6)φ(u)−s(1−Φ(u))]/Φ(u).

Then λ_L=L+x_b√L+y_b(s_L)+o(1). In particular

    Δ/W_pool = [Φ(u)+o_P(1)] exp(−[x_b√L+y_b(s_L)]/α).

This retains the cutoff's order-one term, including the integer cap phase. For example b=1 and s=0 give x_b≈0.10052845 and y_b(0)≈0.06532152. The reference pooled loss is asymptotic to G(L/α).

There is a finer random cutoff as well. Set v_b=Var(min(x_b+Z,b)) and use the **exact** deterministic center J_L=∫_(u_L)^∞ x(v) P(Pois(αv)<C)dv, not its asymptotic surrogate q_L G(u_L). Then

    [−log(Δ/J_L)] / √(L/M)  ⇒  N(0,v_b/[α² Φ(u)²]).             (2)

### Fewer than √L spare slots

Put s=C−L, 1≤s=o(√L). Write λ_L=C+z_L√C. Then z_L→∞, z_L=O(√log L), and

    s ∼ √C·φ(z_L)/z_L²,    q_L ∼ s z_L/√C.

Together with (1) this describes the incremental bill even for one spare slot. If s=L^(β+o(1)) with 0≤β<1/2, the limit of log(Δ/W_pool)/√(L log L) is −√(1−2β)/α. When C=L exactly there is no incremental bill, since all eligible pieces fit.

## Proof

The number eligible by time u is K_M(u)=Σ_i min(N_i(u),C), with independent Poisson counts of mean αu. The optimizer is to take the earliest eligible arrivals, because weights strictly decrease. The derivative of E min(Pois(λ),C) in λ is P(Pois(λ)<C), by the Poisson increment identity. In the two regimes, q(α(u_L+v))/q_L→1 for every bounded v, and q_L≥L^(−O(1)). For each fixed ε>0, at u_L±ε the expected eligible counts are separated from ML by ≍Mε q_L. Their variances are ≤MC², so the true cutoff is u_L+o_P(1) since L≍log M.

At a deterministic time u, the expected unnormalized eligible mass later than u is αM∫_u^∞ x(v)q(αv)dv by the Poisson intensity and the earlier-arrival test. A single bin's second moment is bounded by that of its full untruncated tail, O_α(G(u)²): the Poisson square moment is α∫x²+α²G², and ∫x²≤x(u)G(u)∼G(u)². Summing independent bins gives concentration relative to αM q_L G(u_L). The integral is asymptotic to q_L G(u_L) by the bounded-shift ratio, monotonicity of q and exponential decay of x(v) for v→∞. Sandwich the random cutoff by u_L±ε and let ε↓0. Dividing by the full gamma mass αM(1+o_P(1)) proves (1).

For the Gaussian window divide the shortfall identity by √L and use the Poisson CLT, with uniform integrability from the second moments. The function f(z)=zΦ(z)+φ(z) has f'=Φ, hence a unique root f(b−x)=b with x>0. For the order-one term set z=(C−λ)/√λ. Stirling gives the uniform local expansion at bounded standardized arguments with first correction (u³−3u)φ(u)/(6√λ). Applying it to the stop-loss sum yields

    E[(C−Pois(λ))_+] = √λ f(z)+ zφ(z)/6+o(1).

One way to see the correction is to sum on the standardized lattice of step 1/√λ. The leading integrand (z−u)φ(u) vanishes at its lattice endpoint z, so the trapezoidal endpoint term is zero. The Edgeworth integral is ∫_(−∞)^z (z−u)(u³−3u)φ(u)du=zφ(z), by two integrations of the normal derivatives. Stirling with polynomial errors on a growing O(√log λ) window and a Chernoff bound outside gives the uniform o(1). Substituting λ=L+x_b√L+y and C=L+b√L+s_L into the last formula leaves the constant (s_L−y)Φ(u)+(x_b/2+u/6)φ(u); equate it to s_L. The derivative stays bounded away from zero, proving the claimed expansion.

For (2), at deterministic u=u_L+t√(L/M) the mean count shifts by αΦ(u) t√(ML)+o(√(ML)), where Φ(u) in this coefficient means the normal cdf at b−x_b. The centered eligible count divided by √(ML) converges to N(0,v_b): the per-bin clipped variance divided by L converges by the Poisson CLT and fourth-moment uniform integrability, and Lindeberg holds since each count is ≤C=O(log M). Invert the monotone count by comparing it with ML. At that cutoff scale, each deterministic eligible-tail relative standard deviation is O(M^−1/2)=o(√(L/M)), and so is that of total normalization. On bounded intervals of the scaled cutoff use a finite grid and monotonicity to make these pointwise errors uniform, then shrink the mesh. The negative log of the deterministic eligible tail has derivative tending to 1 since x(u_L)q_L/J_L→1. This transfers the cutoff CLT to (2). Including or excluding the cutoff arrival itself changes the loss by just O_P(G(u_L)/M), negligible here.

For s=o(√L) the same CLT first shows z_L→∞. At a trial z=2√log C the expected shortfall is o(1), so monotonicity and s≥1 give z_L=O(√log L). For that moderate-deviation range, the Poisson mass at C is asymptotic to φ(z)/√C by Stirling. The ratios at C−j are products (C−i)/λ for 0≤i<j. For j of order √C/z the ratio tends to exp(−jz/√C), uniformly on compact scaled intervals, and is bounded by the geometric product (C/λ)^j. Summing once unweighted and once with weight j gives q_L∼φ(z_L)/z_L and s∼√C φ(z_L)/z_L². The same formulas under O(1) perturbations of λ give the bounded-shift ratio used in (1). Logarithms now give the stated exponent when s=L^(β+o(1)).

Archive draws: [March channel-capacity separation](https://github.com/eliottcassidy2000/math/commit/538d1c5232f3401d30c466faec6c98270c3fca45) suggested distinguishing the storage cap from the information cost of a global read; [July saddle versus local Watson expansion](https://github.com/eliottcassidy2000/math/commit/3ecd34d411a75ff772399a102bdbd3bfe3736fbb) suggested measuring the first nonconstant correction at the true cutoff, not at the uncapped mean; [the later graceful-fiber buffer obstruction](https://github.com/eliottcassidy2000/math/commit/56b46fc0ddc499d6d88df177089e91c8d88ca0d8) suggested treating a local buffer as an eligibility constraint, not as a random perturbation of the global budget. Here the exact map from marked cut bins to the readout is the clipped arrival count; a pooled read loses the labels, and a capped read keeps them long enough to impose eligibility. These analogies do not supply a uniform arithmetic limit as the number of marks grows.

## Numerical replay of the exact Poisson threshold

The main claims are analytic. This numerical check solves the finite Poisson equations using adjacent ratios, to exhibit the order-one cutoff correction on ordinary scales.

```js
const normal=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI);
function Phi(x){let a=.5,N=20000;for(let j=1;j<=N;j++)a+=normal(x*(j-.5)/N)*x/N;return a;}
function shortfall(C,lambda){
 const logF=(C+.5)*Math.log(C)-C+.5*Math.log(2*Math.PI)+1/(12*C)-1/(360*C**3);
 let w=Math.exp(-lambda+C*Math.log(lambda)-logF),s=0,q=0;
 for(let j=1;j<=C;j++){w*= (C-j+1)/lambda;q+=w;s+=j*w;if(w<1e-30&&j>C-lambda+100)break;}
 return [s,q];
}
function solve(L,C){
 let lo=L,hi=C+3*Math.sqrt(C*Math.log(C));for(let i=0;i<48;i++){const x=(lo+hi)/2;
 if(shortfall(C,x)[0]>C-L)lo=x;else hi=x;}
 const x=(lo+hi)/2;return [x-L,shortfall(C,x)[1]];
}
let lo=0,hi=2;
for(let k=0;k<55;k++){const x=(lo+hi)/2,u=1-x;if(u*Phi(u)+normal(u)>1)lo=x;else hi=x;}
const x=(lo+hi)/2,u=1-x,y=(x/2+u/6)*normal(u)/Phi(u);
for(const L of [10000,1000000]){
 const C=L+Math.sqrt(L),[offset,q]=solve(L,C);
 console.log({L,offset,q,prediction:x*Math.sqrt(L)+y,oneSpare:solve(L,L+1)[0]});
 if(Math.abs(offset-x*Math.sqrt(L)-y)>.003)throw Error("cutoff approximation");
}
```
