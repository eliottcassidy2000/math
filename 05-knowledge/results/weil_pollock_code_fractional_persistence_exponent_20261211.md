# The Pollock overlap code has an exact fractional persistence exponent

For the two-translate Pollock CRT overlap law, the adaptive code ceiling V has
```
Pr(V > 1−ε) = ε^(β+o(1)),
```
where β∈(3,4) is given by the rightmost real zero of an explicit continued Mellin integral. This replaces the [integer-rung bracket](https://github.com/eliottcassidy2000/math/commit/097791bf98565a42d4236749eb79668ae9da239b) by a single exact logarithmic exponent. It gives an upper bound of the same order on the actual fine-scale high-information fraction in the limsup, even after fixed positive-probability restriction, by [the adaptive coding comparison](weil_pollock_adaptive_information_tail_20261211.md). The equality is for the reference code only; no matching lower bound for actual cells or asymptotic constant is claimed.

## The stopped exponential gives a Mellin quotient

Use Erdős's first-passage formulation with intensity κ du/u and jump c u. Put
```
S(t)=sum of Poisson points u≤t,
W(t)=1+cS(t)−t,       τ=first zero of W,
J(v)=∫₀¹ (1−e^(−vy))dy/y,
F(x)=exp(−x+κ J(cx)),       K(z)=∫₀∞ x^(z−1) F(x) dx  (Re z>0).
```
The process has only upward jumps; its first zero is continuous, almost surely not an arrival, as in the first-passage dictionary. For any real s>0,
```
e^(−s W(t)) F(st) = exp(−s(1+cS(t))+κ J(cst))
```
is an exponential martingale by independent increments. The stopped process is bounded by sup F because W≥0 up to τ. Also F(x)→0 as x→∞ (J(cx)=O(log(2+x))). Stop at τ∧t and send t→∞; the contribution at t on survival is at most F(st)→0. Thus E[F(sτ); τ<∞]=e^(−s). Sending s↓0 using bounded convergence shows τ<∞ almost surely. In addition τ≥1.

Multiply by s^(z−1) and integrate for real z>0. Tonelli and x=sτ give
```
E[τ^(−z)] = Γ(z)/K(z).
```
This supplies all moments of 1/τ, which determine its law on [0,1], for any κ,c>0. The same identity continues analytically wherever the negative-power moment exists. In particular it turns the positive-moment question for τ into a zero question for one scalar function.

## Pin down the critical moment

Write b_j=[x^j]F(x). Subtracting the Taylor polynomial on (0,1) gives the meromorphic continuation, for Re z>−5,
```
K(z) = ∫₀¹ x^(z−1)[F(x)−Σ_(j=0)^4 b_j x^j] dx
       + ∫₁∞ x^(z−1)F(x) dx + Σ_(j=0)^4 b_j/(z+j).
```
At κ=5/3,c=1/4 the first five b_j are 1, −7/12, 83/576, −341/20736, −89/497664. These are the first-passage ladder's coefficients with x sign reversed. On the real interval (−4,−3), K tends to −∞ at the left endpoint and +∞ at the right. Define −β to be its rightmost real root there; it exists, and there is no accumulation of roots by meromorphy and the simple endpoint poles.

Let β_* be the abscissa for positive moments of τ: E[τ^r] is finite for r<β_*. By the earlier integer-rung bounds and scale invariance, β_*∈[3,4]. The transform E[e^(−z log τ)] must be singular at its real abscissa z=−β_*. For completeness, if it were analytic through that point, expand about a real point just to the right using a disk reaching strictly to the left. At a real point to the left all Taylor terms are nonnegative, consisting of tilted moments of powers of log τ. Monotone convergence then gives a finite moment strictly beyond the abscissa, a contradiction. This is the nonnegative-transform version of the Landau argument.

The quotient Γ(z)/K(z) has a removable singularity at z=−3 because both numerator and denominator have simple poles with nonzero residues there. It has no real singularity between −3 and −β, and it has a pole at −β because Γ has no zero. Therefore β_*=β: an earlier abscissa would be analytic, and a later one would make the actual moment transform analytic at a pole.

## From a pole to the full logarithmic tail rate

A critical-moment boundary alone gives only a limsup in general; the pole here closes the other direction. If its order is k≥1, write
```
E[e^((β−s)L)] ∼ C s^(−k),    L=log τ, s↓0, C>0.
```
For scale t, the finite positive measure on u=L/t given by t^(−k)e^(βL−L/t) times the law of L has Laplace transform tending at q≥0 to C(1+q)^(−k). By the continuity theorem for Laplace transforms, it converges weakly to the finite measure C u^(k−1)e^(−u)du/Γ(k). Thus for every fixed δ>0 the unweighted probability of t<L<(1+δ)t is at least a fixed positive multiple of t^k e^(−β(1+δ)t) for large t. The opposite bound on Pr(L>t) follows from Markov with any exponent <β. Let δ↓0 and that exponent ↑β to obtain Pr(τ>R)=R^(−β+o(1)). Scaling the Poisson process gives τ_ε =d= ετ when the initial surplus is ε, so Pr(V>1−ε)=Pr(τ>1/ε) as claimed. The proof does not require simplicity of the pole or exclusion of nonreal poles on the same vertical line.

The diagnostic finds a real zero near z=−3.93756 by numerical quadrature. The theorem defines β by the *rightmost* zero, not by a floating-point root count, and the quadrature below is illustrative rather than a certified enclosure.

## Three links in the argument

- [The integer persistence ladder](https://github.com/eliottcassidy2000/math/commit/097791bf98565a42d4236749eb79668ae9da239b) stops individual Taylor coefficients. Keeping its entire exponential gives the Mellin quotient and retains fractional information.
- [The Pollock adaptive code](weil_pollock_adaptive_information_tail_20261211.md) splits at the last activation for exact lower-end code probabilities. The upper edge instead stops at the first crossing, then applies only the comparison inequality to actual cell masses.
- [The critical Pollock gcd tilt](https://github.com/eliottcassidy2000/math/blob/23a53df98ea337058b67e7082db8a16884303f66/05-knowledge/results/pollock_grazing_critical_gcd_tilt_prime_factor_shape_law_20261211.md) keeps logarithmic scale as a mark before averaging. Here the tilt of log τ is the tool that distinguishes a real tail exponent from a moment bound. The two laws are different.

```javascript
function diagnostic(){
 const c=1/4,la=5/3,b=[1],a=[0];
 let f=1;
 for(let k=1;k<=80;k++){f*=k;a[k]=(k%2?1:-1)*la*c**k/(k*f)-(k===1?1:0);}
 for(let n=1;n<=80;n++){let s=0;for(let j=1;j<=n;j++)s+=j*a[j]*b[n-j];b[n]=s/n;}
 const assert=p=>{if(!p)throw Error("diagnostic");};
 for(const [j,r] of [[1,-7/12],[2,83/576],[3,-341/20736],[4,-89/497664]])assert(Math.abs(b[j]-r)<1e-14);
 function J(x){
  let term=x,s=x;
  for(let j=2;j<=110;j++){term*=-x/j;s+=term/j;}
  return s;
 }
 const pts=Array.from({length:15801},(_,j)=>{const x=1+j/200;return [Math.log(x),Math.exp(-x+la*J(c*x))*(j===0||j===15800?1:j%2?4:2)];});
 function k(z){
  let s=0;for(let j=0;j<b.length;j++)s+=b[j]/(z+j);
  return s+pts.reduce((t,[l,w])=>t+Math.exp((z-1)*l)*w,0)/600;
 }
 let a0=-3.99999,b0=-3.00001;
 for(let j=0;j<40;j++){const m=(a0+b0)/2;if(k(m)>0)b0=m;else a0=m;}
 const z=(a0+b0)/2;
 assert(k(-3.99)<0&&k(-3.01)>0&&z<-3&&z>-4);
 return {b:b.slice(0,5),bracket:[-b0,-a0],z};
}
console.log(diagnostic());
```
