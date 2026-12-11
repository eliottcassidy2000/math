# An exact low-information law for the adaptive Pollock overlap code

The fixed-r Pollock overlap law has an adaptive coding ceiling whose lower tail can be computed exactly. Put A=(5/3) binom(r,2). For **every fixed event E of positive probability** on the prime coordinates, and every 0<x≤1/5, the log-product's normalized grid surprisal J_h satisfies
```
liminf Pr(J_h < x | E) ≥ [e^(−Aγ) 4^A / Γ(A)] ∫₀ˣ t^(A−1)/(1−t) dt.
```
The same holds if the grid masses are calculated in the conditional law. For two translates, at least about 20.076% of the mass has exponent below 1/5 in the liminf, even under each such restriction. The formula is exact for the **reference code**, and a one-sided bound for the actual distribution. It also improves the upper Shannon dimension from 5/12 to at most about 0.415316 for two translates. This is a statement about the limiting CRT law.

## The adaptive code at the true digit scale

Write h=e^(−T), P=e^(T/4), and normalize a prime's scale to u=4 log(p)/T. Let Q_h=floor(X/h) for the centered Pollock log product. In the [activation law](pollock_all_shift_overlap_dimension_and_gap_clock_20261211.md), ordinary digits are O_r(p^−4). Among good primes, the chance of two distinct index-pair collisions is O_r(p^−2), since the two pair differences are independent uniform residues. With exactly one collision, at a split prime an equal shift has deficit three while a nonzero root-difference shift has deficit one (the root flag is Sidon for all sufficiently large split primes). The probabilities of each occurring type are positive constants times 1/p plus O_r(p^−2). At a transposition prime the unique simple type is the equal shift. Thus almost surely only finitely many multiple collisions occur, and on all other active digits the inverse log mass is log p+O_r(1). The inactive corrections up to P cost O_r(log T) and the expected number of activations is O_r(log T). Finitely many initial or multiple collisions have a finite random cost. These estimates hold after conditioning on any fixed E as well.

By [fixed-field Chebotarev](https://arxiv.org/abs/1803.02823) and the small Bernoulli probabilities, the activated u in compact subintervals of (0,1] converge to a Poisson process Π of intensity A du/u. The sum of normalized log-primes below scale β has expected size O_r(β)+o(1), so prefix information up to u=t converges after division by T to S(t)/4, where S(t)=sum of the points ≤t of Π. The convergence, joint for finitely many cutoffs and their next-activation scales, is stable under fixed restrictions E: finite-coordinate restrictions are independent of the escaping bands, and approximate arbitrary E in probability by finite-coordinate events. The small-scale estimate takes care of the omitted prefix.

Use [Sehrawat's adaptive entropy code](https://arxiv.org/pdf/2603.11196v18#page=98) in the distributional form of [Erdős's original-totient analysis](https://github.com/eliottcassidy2000/math/commit/f4e8b9dc0a6a588e991ce228800e975ef58bc49f). For finitely many cutoffs t, encode the digits up to e^(tT/4) exactly, using their joint probability. Also tag the next activation scale u below 1 rounded down to a fixed mesh of width ζ, the number of activations up to P, and the grid index of the remote tail beyond P. The tail has expected grid index O(1) since E(tail)≪_r P^−4=h. The two integer tags have o_P(T) cost by using fixed polynomially decaying code probabilities. Given all tags, the unencoded primes up to P contribute O_r((1+count)e^(−u T)), so uniform coding among possible cells costs at most (1−u)T+o_P(T). Assign a fixed prior to the finite cutoff/mesh tags and average the reference codes, which pays only O(1) over the best choice. For any true law ν on cells, the event that its probability is less than e^(−δT) times the reference probability has ν-probability at most e^(−δT). Under ν=μ(·|E) this compares the true cell surprisal with the code. Conditional and unconditional surprisal differ by o_P(1) after division by T: ν(I)≤μ(I)/Pr(E), and the opposite comparability up to e^(−δT) again follows by summing over cells.

Pass to the Poisson limits and take an increasingly fine cutoff grid (including 1), with ζ and δ tending to zero. The resulting stochastic ceiling is
```
V_A = inf_(0<t≤1) [ S(t)/4 + 1−U(t) ],
```
where U(t) is the next point capped at 1. Dense cutoffs suffice: at each jump its cost from just below is approximated by cutoffs below that jump, and t=1 is explicit. Thus at continuity points x, liminf Pr(J_h<x|E)≥Pr(V_A≤x); equivalently one may use the strict lower tail at every x by approximation. The actual distribution need not equal this reference law.

## The exact lower fifth of the code distribution

Let B be the largest point of Π; it has CDF b^A. By scaling the remaining points by 1/B, the remainder is an independent copy of Π. Let (D,V) be its total point sum and its code optimum, jointly. Splitting cutoffs before and after B gives
```
V_A  =d=  min( B(1+D)/4, 1−B+B V ).
```
For x≤1/5 the two ways to attain cost ≤x are disjoint up to a null set: the first requires B≤4x and the second B≥1−x. The first probability is C(4x)^A, where C=E[(1+D)^−A]=Pr(D≤1)=e^(−Aγ)/Γ(A+1). Indeed the scale-invariant sum satisfies D =d= B(1+D'), and P(D≤s)=s^A P(D≤1) for s≤1. The constant also follows from its [Poisson-sum Laplace transform](https://user.math.uzh.ch/barbour/pub/Barbour/ABT_PDScaleInvt.pdf): at large argument v it is asymptotic to e^(−Aγ)v^−A, whereas the displayed power CDF gives CΓ(A+1)v^−A.

With F(x)=Pr(V_A≤x), the second probability is the integral of 1−((1−x)/(1−v))^A against dF(v) on [0,x]. Integration by parts yields
```
F(x)=C(4x)^A + A(1−x)^A ∫₀ˣ F(v)/(1−v)^(A+1) dv.
```
In particular F is continuous on this interval and F(0)=0 (the largest point is <1 and the total sum is positive). Differentiating gives F'(x)=C A4^A x^(A−1)/(1−x). This is the claimed integral. The denominator 1−x is the gain from allowing a blank interval instead of always coding a fixed full prefix.

For the mean, compact support implies Pr(J_h>1+y)≪e^(−yT) for y≥0, by counting cells, so the limiting stochastic bound also bounds the upper Shannon dimension by E[V_A]. Compare with D_A/4, the after-last-point cost using the same Poisson process. Integrating the CDF improvement over [0,1/5] gives the explicit bound
```
upper Shannon dimension ≤ A/4 − C A4^A ∫₀^(1/5) (1/5−v) v^A/(1−v) dv.
```
It can be combined with the [earlier bounds](weil_pollock_overlap_renyi_dimensions_20261211.md) for larger r. For the pair its right side is about 0.41531586. No Shannon convergence is claimed.

## Connections and numerical diagnostic

- In the [original-totient reference code](https://github.com/eliottcassidy2000/math/commit/f4e8b9dc0a6a588e991ce228800e975ef58bc49f) the corresponding point costs are u rather than u/4; that changes the disjoint-cost interval from 1/2 to 1/5 here. The analogy is a coding theorem on independent prime coordinates, not a pointwise derivative result.
- [The Pollock Rényi split](weil_pollock_overlap_renyi_dimensions_20261211.md) used a single blank window to show a positive chance of heavy cells. Optimizing the window discovers an explicit continuum of low-information frequencies.
- [Relative phase at cap 16](https://github.com/eliottcassidy2000/math/commit/e8fe1fea8c2e0cd49fd1507753b451dde736544d) retains a small mark after forgetting common origin. Here the next-activation scale is a small mark that saves a macroscopic number of nats in a one-sided code; it does not reconstruct the true cell probability.

The diagnostic sums the convergent geometric-series expansions of the integrals. The formulas above, not floating-point values, give the bounds.
```javascript
function diagnostics(){
 const gammaE=0.5772156649015329;
 const gamma=x=>{
  const p=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.5073432786869,-0.13857109526572,9.98436957802e-6,1.50563273515e-7];
  const z=x-1,t=z+7.5;
  return Math.sqrt(2*Math.PI)*t**(z+0.5)*Math.exp(-t)*(0.9999999999998099+p.reduce((a,v,i)=>a+v/(z+i+1),0));
 };
 function bounds(A,x){
  const C=Math.exp(-gammaE*A)/gamma(A+1),K=C*A*4**A;
  let F=0,gain=0;
  for(let j=0;j<80;j++){
   F+=K*x**(A+j)/(A+j);
   if(j)gain+=K*x**(A+j+1)/((A+j)*(A+j+1));
  }
  return {F,gain,shannonUpper:A/4-gain};
 }
 const one=bounds(1,0.2);
 if(Math.abs(one.F+4*Math.exp(-gammaE)*Math.log(0.8))>1e-13)throw Error("intensity-one normalization");
 const pair=bounds(5/3,0.2);
 if(!(pair.F>0.2007&&pair.F<0.2008&&pair.shannonUpper>0.4153&&pair.shannonUpper<0.4154))throw Error("pair check");
 return {one,pair};
}
console.log(diagnostics());
```
