# Evolving-background frontier clock: quarter-power loss and shared edge dependence

This extends the [fixed-background outer-frontier calculation](https://github.com/eliottcassidy2000/math/blob/e541507cf8e8b85de2f06050848b31b8b9ed69c4/research/cauchy-cellular-automaton-outer-frontier-arbitrary-alphabet.md) to the actual evolving homogeneous background. Choose an elementary-radius local truth table uniformly, with q alphabet symbols and any fixed radius r≥1. Start from symbol 0 everywhere except one mark 1. An edge fails if its most distant possible site ever agrees with the evolving uniform background. This is a random ensemble of cellular automata, not a statement about unpredictability or about fixed Rule 30 center behavior.

Let D be the first repeat time of the uniform background, and let μ be the transient and λ the cycle length, so μ+λ=D. Then the failure probability of either edge satisfies
     
    q^(1/4) P(left fails) → C₁ = √(π/2) (2/3) 2^(1/4) Γ(5/4).
    q^(1/2) P(both fail) → C₂ = (π/2)^(3/2)/2.

In particular the two edges are not asymptotically independent at this scale: C₂>C₁². Their shared variable is the background cycle length, not shared nonuniform truth-table inputs.

## Exact product

On a homogeneous background b, the outermost candidate site has one input a at the inside end and all other inputs b. It stays distinct exactly while a≠b. On these regular frontiers, every nonuniform row for the left edge is distinct from every such row for the right edge: since at least three sites occur in the neighborhood, the common interior reveals b, and the marked ends differ. Conditional on the complete background, the left and right edge continuations are independent, and entry rows visited on distinct background phases are independent.

Given (μ,λ), avoid collapse throughout the μ transient updates with probability (1−1/q)^μ. Condition on doing so. Start the cyclic clock with one nonbackground symbol already recorded at phase zero. At cyclic step j≥1, exactly floor(j/λ) symbols have already been seen in the target phase, provided there has been neither a collision nor collapse. Drawing the background symbol has probability 1/q and kills the edge. Drawing a previously seen nonbackground symbol produces an exact repeating edge state/phase and protects it forever. Therefore define
     
    Sλ(t) = ∏_{1≤j≤t} max(0,1−(1+floor(j/λ))/q).
    fλ = (1/q) ∑_{t≥0} Sλ(t).
    Fμ,λ = 1 − (1−1/q)^μ(1−fλ).
     
The exact marginal and joint failures are E[F] and E[F²], under
     
    P(D=n, λ=l) = q^(-1) ∏_{1≤j<n}(1−j/q),  1≤l≤n≤q.
     
Indeed, at the first background collision each earlier point is equally likely as its target. At q=2 the formulas give left and right full-speed probability 3/8, and joint success 5/32.

## Scaling and constants

D/√q tends to the Rayleigh law R with survival exp(−s²/2), and λ/√q tends to Λ=UR, with U independent uniform on [0,1]. If λ/√q is in a compact subset of (0,∞), put t=x√(λq). Expanding the logarithm of the product gives Sλ(t)→exp(−x²/2), uniformly over compact x. The total exponent is −t²/(2λq)+O(t/q); the quadratic-error sum is O(t/q²+t³/(λ²q²)) there. For domination, ∑floor(j/λ) is at least (t−λ)_+²/(2λ), so fλ≤C√(λ/q)+C/q, using λ≤q. Riemann summation yields fλ∼√(πλ/(2q)). The transient loss is at most μ/q, negligible in scaled first and second moments by the Rayleigh tail bound for D. Uniform integrability follows from P(D>t)≤exp(−t(t+1)/(2q)). Thus the constants are √(π/2) E[√Λ] and (π/2) E[Λ]. Strict inequality of the latter over the square of the former follows from nonconstant Λ.

A further clock consequence: conditional on λ/√q→ℓ>0 and μ=O(√q), the time to stop generating fresh symbols, divided by q^(3/4), has survival exp(−x²/(2ℓ)). On the rare event of collapse instead of repeat, the same scaled time has the half-normal density √(2/(πℓ))exp(−x²/(2ℓ)) on x≥0. The repeat time and the failure time are different measures of the same product: the repeat chance grows with phase occupancy, while the failure chance is one fresh bad symbol per step.

## Numerical replay of the finite products

Here the geometric sums are evaluated by floating point with a tiny tail cutoff; the product identities above are exact. No randomized sampling is used.

```js

function conditionalCycle(q,lam) {
 let s=1,f=0;
 for(let j=1;s>1e-16;j++){f+=s/q;s*=Math.max(0,1-(1+Math.floor(j/lam))/q);}
 return f;
}
function integrate(q){
 let s=1,f=0,g=0,v=[0],not=1-1/q;
 for(let n=1;n<=q && s>1e-16;n++){
  v[n]=1-conditionalCycle(q,n);let p=1;
  for(let l=n;l>=1;l--){const a=1-p*v[l];f+=s/q*a;g+=s/q*a*a;p*=not;}
  s*=1-n/q;
 }
 return [q,f,g,q**.25*f,q**.5*g];
}

const r=integrate(2);if(r[1]!==5/8||r[2]!==13/32)throw Error("binary");
for(const q of [64,256,1024,4096,16384])console.log(integrate(q));
```
