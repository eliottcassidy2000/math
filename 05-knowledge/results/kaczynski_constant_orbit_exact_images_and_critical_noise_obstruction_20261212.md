# Exact constant-orbit reflection and an unconditional critical noise obstruction

2026-12-12. Refines [the constant-orbit reflection estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797058846542429), [Shannon's common-witness fan](https://github.com/eliottcassidy2000/math/commit/9a6a193e00b7cdf88d92dc29ee181ede4e8b4f64), and [the bank-count crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1797058618492849). The statements here do not assert the all-coupon fixed-size law at the near-half crossover.

## One exact modular read for the constant orbit

Let S_m be a fair sign walk with m steps, and A=m−2r>0. The hit probability of the constant orbit at radius r is exactly

    U(A) = A Pr(S_m≡A mod 2A).

This holds at every m,r, with no moderate-deviation hypothesis. Indeed the hit event is max_i|2S_i−S_m|≥A. For a fixed terminal s with |s|<A and s≡A mod 2, write i=(s+A)/2, so the transformed avoidance walk is a unit-step walk from i to A−i in {1,…,A−1}, killed at 0,A. For p_m(z)=Pr(S_m=z), its killed mass by the two-wall image formula is
    Σ_(l∈Z)[ p_m(A−2i+2lA) − p_m(A+2lA) ].
The image formula follows by checking the walk recurrence, the zero boundary conditions, and the delta initial condition. The endpoint constraint is built into this path count. Summing over i=1,…,A−1, the first term uses every integer of the correct parity except those congruent to A mod 2A, exactly once. The second subtracts A−1 copies of that congruence mass. Subtract avoidance from one, giving the identity. The equivalent Fourier certificate is one half times Σ_(j=0)^(2A−1) (−1)^j cos(πj/A)^m. Exhaustive replay below checks all 72 admissible cases through m=16.

At the crossover v=Pr(S_m≥A)∼κ/m², put u=A/sqrt(m). Then the miss probability of this single constant orbit at the standard center, in either bank model, is

    (1+o(1)) e^(−2log 2) (8πκ²)^(2log 2)
             m^(−8log 2) (log m)^(2log 2).

Indeed Stirling gives p_m(A)=(2/sqrt(m))φ(u)(1+o(u^(-2))) and v=(1−Φ(u))(1+o(u^(-2))); the latter follows by summing the local Gaussian approximation to 2u, whose relative error is O(log²m/m), and allowing the lattice endpoint error O(u/sqrt(m)). Hence u²=4log m−log log m−log(8πκ²)+o(1), and A p_m(A)/v=2(u²+1)+o(1) by the first two Mills terms. In U(A), the odd multiples starting at 3A are negligible. At bank size (log N_m+x)/(2mv), the mean number of hits is 2(log 2)(u²+1)+o(1), since log N_m=m log 2−log(2m)+o(1). This gives the Poisson answer, and the fixed-bank log correction is negligible since U(A)=O(log m/m²). The result identifies the multiplicative prefactor behind the previously obtained power m^(−8log 2+o(1)).

## At critical bank noise, an unconvolved Poisson Gumbel is impossible

Let K be the random number of iid words until full coverage (with any of the radius rules under discussion), and T the corresponding unit-rate Poisson arrival time, under the same word bank with independent arrival gaps. Set μ_m=(log N_m)/(2m v), a_m=1/(2m v). Assume v∼κ/m² with κ>0. **If (T−μ_m)/a_m is tight, every subsequential Poissonized limit is a convolution of some law with a centered Gaussian of variance 2κ log 2. In particular no such limit can be an ordinary Gumbel.** This conclusion is unconditional on whether the fixed-size law has a limit.

Indeed tightness implies T/μ_m→1 since a_m/μ_m→0. Also T→∞ implies K→∞ in probability; conditional on K, T is a sum of K independent mean-one exponentials, so T/K→1 in probability and hence K/μ_m→1. The conditional characteristic function of (T−K)/a_m tends in probability to exp(−κ(log 2)t²), by the exponential characteristic function and K/a_m²→2κ log 2. The centered fixed-size statistic (K−μ_m)/a_m is tight as the difference of two tight variables. Along any subsequence extract a further weak limit for it, and use the conditional characteristic function to identify the Poissonized limit as its Gaussian convolution.

The characteristic function modulus of standard Gumbel is sqrt(π|t|/sinh(π|t|)), by the [gamma reflection identity](https://dlmf.nist.gov/5.5). This exceeds exp(−κ(log 2)t²) for sufficiently large |t|, whereas every such Gaussian convolution has modulus at most that bound. This is a strict obstruction at the critical scale itself, not just above the bank noise scale; it does not exclude a Gaussian-convolved Gumbel or another Gaussian-convolved law.

```js

function replay(){
 let cases=0;
 for(let m=1;m<=16;m++){
  const paths=Array(m+1).fill(0),mass=Array(2*m+1).fill(0);
  for(let w=0;w<2**m;w++){
   let S=0;for(let i=0;i<m;i++)S+=w>>i&1?1:-1;
   mass[S+m]++;
   let x=-S,M=Math.abs(x);
   for(let i=0;i<m;i++){x+=w>>i&1?2:-2;M=Math.max(M,Math.abs(x));}
   paths[M]++;
  }
  for(let A=m;A>=1;A-=2){
   let left=paths.slice(A).reduce((a,b)=>a+b,0),right=0;
   for(let j=-m;j<=m;j++)if((j-A)%(2*A)===0)right+=A*mass[j+m];
   if(left!==right)throw Error("identity");cases++;
  }
 }return cases;
}
console.log(replay());
```
