# Growing power, rather than growing height: a Farey aspect law

The [all-power exact path](https://github.com/eliottcassidy2000/math/blob/1c949ef5cebc3d13e0984632bd1b6ea59935dd1e/research/mondrian-all-power-axis-exact-frontier-and-quartic-wall.md) fixes the power and optimizes over budgets. Keep the 24-piece primitive frame but let the power k grow. Axis scales are x^k,y^k, with root-product budget xy≤c k² (equivalently scale-product budget B=(c k²)^k). Use rho=log(672/275)>0 and measure aspect by E_k=min |rho−k log(y/x)|, so exp(E_k)−1 is the usual aspect excess. For k≥5 the previous exact wall census leaves only x=y forbidden. Alternatively, every other fixed affine wall is excluded for sufficiently large k by its finite nonzero rational valuation vector. This is a different asymptotic from the [fixed-power Roth law](https://github.com/eliottcassidy2000/math/blob/bfcd1899f5823c97690519db4dc8a6b63cc6f099/research/mondrian-power-axis-higher-degree-aspect-law-and-square-direction-density.md).

**Below threshold** (rho sqrt(c)<1), the winner eventually has roots (n,n+1), with n(n+1)≤c k² maximal, and E_k→1/sqrt(c)−rho. Indeed among x<y the largest feasible x/y is n/(n+1): write y=x+h, h≥1, so x≤n and x/(x+h)≤n/(n+1). That ratio is eventually below exp(−rho/k), and swapping any x>y makes it strictly closer in logarithmic aspect at identical budget.

**Open plateaus.** If rho sqrt(c)>1 is not an integer, set H=floor(rho sqrt(c)), t_k=k/rho−1/2. Then
```
k E_k = rho² min_{1 ≤ h ≤ H} ||h t_k||/h + O_c(1/k)
      = rho² distance(t_k, Farey grid of order H) + O_c(1/k).
```
Distance is circular, and || · || is distance to an integer. Thus if g_i are the consecutive Farey gaps on [0,1], the limiting tail over integer powers 1≤k≤K is Σ_i max(g_i−2z/rho²,0) for z≥0. The exact limiting mean is rho² Σ_i g_i²/4, and the upper endpoint is rho² max_i g_i/2. On the first plateau this is a uniform law on [0,rho²/2]; on the second it is uniform on [0,rho²/4]. The entire law stays constant until the next threshold c=(integer/rho)².

**Thresholds.** If rho sqrt(c)=H is a positive integer, the same law uses one-sided distance `{H t_k}/H` for the h=H option and symmetric distance for h<H. The asymptotic equivalence in this case is outside a set of powers of natural density zero. In geometric terms the old Farey knots cover both sides, whereas new knots of denominator H cover only to their right. For a Farey gap g_i with right endpoint denominator q_(i+1), the corresponding tail term is max(g_i−(1+1_(q_(i+1)<H))z/rho²,0). Endpoints 0 and 1 have denominator 1. In particular at the first threshold the law is uniform on [0,rho²], not the law immediately above it.

## Proof of the quantization

When c≥1/rho², a feasible choice with h=1 gives E_k=O(1/k) by rounding the real solution in x downward near the threshold. A competitive pair must therefore have y=x+h with h>0 and k log(1+h/x)=rho+O(1/k). Since x≤sqrt(c)k, this gives h≤rho sqrt(c)+O(1/k). The real root is
```
x_*(h) = h/(exp(rho/k)−1)
       = h(k/rho−1/2) + h rho/(12k) + O_c(k^(−3)).
```
For fixed h<rho sqrt(c), the nearest integers on both sides of this root are affordable. On O(1) neighborhoods of the root the derivative of k log(1+h/x) is −rho²/(hk)+O_c(k^−2). A closest integer therefore gives rho²||h t_k||/h for k times the error, up to O_c(1/k). Monotonicity rules out all further integers. At h=H=rho sqrt(c) the affordability boundary is
```
x_max(real) = H(k/rho−1/2) + H rho/(8k) + O_c(k^(−3)).
```
This admits the floor but normally not the ceiling of H t_k. The exception is within O_c(1/k) of an integer and has density zero by equidistribution. This yields the one-sided option. The floor always gives a bounded kE_k, including on the exceptional set, so omission does not distort either tail or mean.

The [Hermite–Lindemann consequence](https://math.stanford.edu/~ksound/TransNotes.pdf) says rho cannot be nonzero algebraic, because exp(rho)=672/275 is rational. Hence 1/rho is irrational. Weyl's criterion follows here from summing the bounded geometric series at every nonzero Fourier mode: t_k is uniform mod 1 as k varies. The tail formulas now follow by subtracting the intervals covered inward from the two endpoints of each Farey gap. This is exponent sampling at a jointly growing budget, not log-budget sampling within a fixed Pell family.

## Replay of finite cases

```js
const rho=Math.log(672/275), nd=x=>Math.abs(x-Math.round(x));
for(const c of [.4,2,6,14]) for(const k of [50,100,200]){
 const T=Math.floor(c*k*k), H=Math.floor(rho*Math.sqrt(c));
 let found=Infinity;
 for(let x=1;x<=T;x++){
   const top=Math.floor(T/x), ystar=x*Math.exp(rho/k);
   for(const y of [1,top,x-1,x+1,Math.floor(ystar),Math.ceil(ystar)])
     if(y>=1 && y<=top && x!==y)
       found=Math.min(found,Math.abs(rho-k*Math.log(y/x)));
 }
 const est=H?rho*rho*Math.min(...Array.from({length:H},(_,j)=>nd((j+1)*(k/rho-.5))/(j+1))):1/Math.sqrt(c)-rho;
 if(Math.abs((H?k*found:found)-est)>.03)throw Error([k,c,found,est]);
}
```

The [June Farey ordering archive](https://github.com/eliottcassidy2000/math/commit/77d0a8866778ae4d9a6f618418ba95b879523387) counted rational event positions for a runner model. Here the same Farey grid is a quantizer for a rotating fractional phase: the gap lengths, not just their count, give the actual distribution. The [Mondrian affine wall card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/axis-gcd-gap-and-reciprocal-collision-sieve.md) identifies the excluded equal-scale line before this limiting comparison. None of this establishes bounded partial quotients for any fixed higher-degree target.
