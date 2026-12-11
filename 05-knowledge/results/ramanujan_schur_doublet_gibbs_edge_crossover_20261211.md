# A Gaussian crossover in the population of stable Schur doublets

**PROVED for the balanced stable cyclic Schur sector, not raw Rule 30.** At circumference 30t with 15t particles, sample a stable inventory with weight exp(−βr) at winding r. Take β=b/√t. The fraction belonging to a doublet is exponentially small in √t, but the prefactor changes at two distinct b values. At the upper transition its exact crossover is a Gaussian CDF. This concerns sampling *inventories*: a doublet contributes two inventories.

Put c=π√(2/3), b_B=c/(2√B), and κ_B=c/(4B^(3/2)). Let D_t(β) be the probability that the sampled inventory lies in a doublet. Set Z_B(β)=Σ_(m=0)^(Bt) p(m)e^(−βm). The [exact packet census](https://github.com/eliottcassidy2000/math/commit/cd30b1f3b1113f43ef12320f68841f6a65b8d708) gives

    D_t(β)=4t e^(−13βt) [Z_2(β)−e^(−2βt)] / Z_15(β).

All stable inventories at winding r≤15t are counted by p(r), since both sides of the allowed rectangle are 15t. Packet completions run through h=r−13t between 0 and 2t, with precisely one missing completion per shift at the upper end. The subtraction is relatively exponentially small for bounded b and does not shift either transition.

**Uniform inventories (β=0):**

    D_t(0) ∼ 4t √(15/2) exp[−c(√15−√2)√t].

**Upper transition:** at β=b_2/√t+θ/t^(3/4) with θ fixed, or uniformly for θ in a compact set,

    D_t(β)/(4t e^(−13βt)) → Φ(θ/√κ_2),

where Φ is the standard Gaussian CDF and κ_2=π/(8√3). At the exact critical tilt, only half of the full partition saddle enters the doublet numerator. When b>b_2 is fixed the normalized ratio tends to 1. The other transition, at b_15=π/√90, changes the *denominator* from an edge regime to an interior one. In particular a transition in the winding of all inventories need not be a transition in that of doublets.

## One partition sum gives both transitions

Use g_b(x)=c√x−bx on [0,B]. Its maximizer is at B for b≤b_B, and at x_b=(c/(2b))² otherwise. From [Hardy–Ramanujan (1.41)](https://ramanujan.sirinudi.org/Volumes/published/ram36.html) and elementary lattice Laplace sums:

- Fixed b<b_B: Z_B(b/√t) ∼ e^(√t g_b(B)) / [4√3 B(b_B−b)√t]. Under the associated weights, (Bt−m)/√t tends to Exponential(rate b_B−b).
- Fixed b>b_B: set κ_b=c/(4x_b^(3/2)). Then Z_B(b/√t) ∼ e^(√t g_b(x_b)) t^−1/4 √(2π/κ_b)/(4√3 x_b). The centered variable (m−tx_b)/t^(3/4) tends to Normal(0,1/κ_b).
- With b=b_B+θ t^−1/4: Z_B(b/√t) ∼ e^(√t g_b(B)) t^−1/4 /(4√3 B) times the integral of exp(−θz−κ_B z²/2) over z≤0. The limiting centered variable has the associated truncated normal law.

For the first statement put m=Bt−u√t. Relative to the endpoint exponent the exponent tends to −(b_B−b)u; for the second put m=tx_b+z t^(3/4), and for the third put m=Bt+z t^(3/4). The derivatives of g_b give the displayed limits. To justify these Riemann sums, on x≥ε Hardy–Ramanujan supplies a uniform relative o(1) in the prefactor. The strict maximizing gap makes x<ε exponentially negligible for sufficiently small ε. Concavity bounds the first regime by the tangent at B, while in the quadratic regimes g_b″(x)≤−c/(4B^(3/2)) on (0,B]. These bounds give integrable exponential or Gaussian majorants respectively, uniform for bounded θ.

At the upper transition apply the third calculation to Z_2 and the same expansion around x=2 to Z_15, now with both signs of z. Their ratio is the truncated/full Gaussian integral ratio. Completing the square gives the stated Φ. In this window the endpoint deletion changes the ratio by o(1), since p(2t) grows exponentially in √t. The lower transition uses the same third formula at B=15, but Z_2 remains in its endpoint regime. These formulas give both prefactors and the logarithmic rate throughout; e.g. t^(−1/2) log D_t tends to −13b+max_[0,2]g_b−max_[0,15]g_b. The conditional doublet winding is shifted by 13t from the B=2 law; ignore the endpoint correction only after comparing it to the full sum.

## Archive and numerical control

The [July S135 one-sided-charge saddle](https://github.com/eliottcassidy2000/math/commit/a1ce61846ae87f51db57f8b0b8f17a1f134fafac) suggests separating the exact charge reduction from the asymptotic localization. Its saddle is on a different continuous integral and does not give this partition transition. The exact Schur charge telescope supplies the count, while the partition paper's link from the product to (1.41) supplies the prefactor: the weaker (1.36) alone does not identify the critical Gaussian window. The quartic-looking t scale here is simply the curvature scale of c√m, not a stochastic Rule 30 trajectory scale.

Pentagonal recurrence below computes partitions exactly. The conversion to logs is numerical, for comparing leading asymptotics at t=100,400,1600; the harmless edge subtraction is omitted from this control. At θ=0 the normalized ratios are approximately 0.56891,0.54780,0.53346; the exact asymptotic limit is 1/2.

~~~js
const c=Math.PI*Math.sqrt(2/3), B=2, k=c/(4*B**1.5);
const p=[1n]; const ts=[100,400,1600], N=15*ts.at(-1);
for(let n=1;n<=N;n++){
 let v=0n;
 for(let j=1;;j++){
  const g=j*(3*j-1)/2;if(g>n)break;
  const u=j*(3*j+1)/2;
  v+=(j&1?1n:-1n)*(p[n-g]+(u<=n?p[n-u]:0n));
 }
 p.push(v);
}
function logBig(v){
 const s=String(v);
 return Math.log(Number(s.slice(0,16)))+Math.max(0,s.length-16)*Math.log(10);
}
function sums(t,beta,cut){
 const a=Array.from({length:cut*t+1},(_,m)=>logBig(p[m])-beta*m);
 const x=Math.max(...a);
 return x+Math.log(a.reduce((s,v)=>s+Math.exp(v-x),0));
}
for(const t of ts){
 const z=sums(t,0,2)-sums(t,0,15)+c*(Math.sqrt(15)-Math.sqrt(2))*Math.sqrt(t);
 const ratios=[-0.5,0,0.5].map(theta=>{
   const beta=c/(2*Math.sqrt(2*t))+theta/t**.75;
   return Math.exp(sums(t,beta,2)-sums(t,beta,15));
 });
 console.log(t,Math.exp(z)/Math.sqrt(15/2),ratios);
 if(Math.abs(ratios[1]-.5)>.075)throw Error("critical half");
}
~~~
