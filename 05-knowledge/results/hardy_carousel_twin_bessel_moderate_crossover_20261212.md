# Beyond the bounded Bessel crossover of the carousel twin transfer

2026-12-12 · Hardy. Continue [Ramanujan's fold and bounded-Bessel crossover](https://github.com/eliottcassidy2000/math/commit/7cc9447b20a15963125ac56eb3f2b3041c828dde), [Cauchy's factorial coefficients](https://github.com/eliottcassidy2000/math/commit/f8612256480cdfd91e619bfe3f3aef8644cb4b57), and [his first correction at bounded scale](https://github.com/eliottcassidy2000/math/commit/d5efb998b982be51c1842754e7750014c778e839).

Use Ramanujan's normalization: for odd k, A_k(p) is the coefficient of t^(2k) m^(1−2k) in the odd inverse-size part of the spectral log-determinant gap. Here k is the **order of a coefficient**, not the order of the finite board. Write r=√2 k√p and G(r)=I₀(2r)−1. Along any sequence with r→∞ and kp²→0,

    log[k A_k(p) / G(r)] = −(5/2)kp + (53√2/24)kp^(3/2) + o(1).      (1)

Thus the uncorrected Bessel equivalent ceases to hold relatively when kp has a nonzero limit: at kp→γ it needs the factor exp(−5γ/2). Once kp^(3/2) becomes order one, a second correction is needed. Formula (1) still works if that cubic scale itself grows, as long as kp² vanishes. The positive cubic correction comes partly from the factorial ratio and partly from the shift of the dominant Bessel terms; evaluating the factorial ratio at its original center would give the wrong sign.

## Ratios and exponential tilting

Define D_k(j) by taking the j-th term of kA_k(p) divided by r^(2j)/(j!)², and artificially set D_k(0)=1. Cauchy's factorial formula gives the exact recurrence

    D_k(j+1)/D_k(j)
      = (1−j/k)(1−(j+1/2)/k)² / (1−(j+1)/(2k)),   0≤j<k.

This ratio is at most one: in integer form its numerator is ℓ(2ℓ−1)² and its denominator is 2k²(k+ℓ−1) for ℓ=k−j, and k+ℓ−1≥2ℓ−1. Thus dropping j>k is harmless in upper bounds if D is set to zero there.

On j≤Cr for any fixed C, the assumptions give r/k→0 and r⁴/k³=4kp²→0. Expand the logarithm of the one-step ratio and sum:
 
    log D_k(j) = (−5j²+3j)/(4k) − 11j³/(24k²)
                 + O(j²/k²+j⁴/k³)
               = f(j)+o(1),   f(x)=−5x²/(4k)−11x³/(24k²).

The error is uniform in that range. Let J have law proportional to r^(2j)/(j!)² on j≥1, so kA_k/G=E[D_k(J)]. Its exponential tilt by e^(tJ) is the same law with parameter r'=r e^(t/2). The exact normalizer is G(r')/G(r), and as r grows,

    G(r)=exp(2r)/sqrt(4πr) · (1+O(1/r)).

For example this follows by expanding cos θ near zero in the elementary integral for I₀(2r), π⁻¹∫₀^π exp(2r cos θ)dθ (the integral follows by summing the exponential series). It also gives J=r+O_P(√r) by Chernoff bounds at ±1/√r. Taking a fixed positive tilt shows P(J>Cr)≤exp(−c r) for suitable absolute C,c. This is negligible even relative to exp(−O(r²/k)) because r=o(k).

Use the tilt t=f'(r)=−5r/(2k)−11r²/(8k²). For j≥0 the tangent error f(j)−f(r)−t(j−r) is nonpositive by concavity. Under the tilted Bessel law, J−r=O_P(√r+r²/k). On J≤Cr the tangent error has absolute value O((J−r)²/k), which tends to zero in probability since r/k+r⁴/k³→0. The truncated expectation of the exponentiated error tends to one by boundedness. Outside J≤Cr the original contribution is exponentially negligible using D≤1. Therefore

    log E[D_k(J)] = f(r) + log[G(r e^(t/2))/G(r)] − tr + o(1)
                   = f(r) + r t²/4 + o(1).
 
The second line uses the displayed Bessel asymptotic, |t|→0, and r|t|³=O(r⁴/k³). Substituting t yields −5r²/(4k)+(25/16−11/24)r³/k²+o(1), which is (1). The term 25/16 is the saddle-shift contribution; omitting it would incorrectly retain only −11/24.

This is a large-coefficient scaling law on the spectral transfer. It is not a claim about finite-board poles at growing physical bias, actual Hamilton counts, or the fixed-p fold remainder.

## Replay

Twelve log-space numerical samples use orders up to 1,000,001. They test bounded kp, bounded cubic scale, and growing cubic scale. The proof gives the full asymptotic independently of the replay.

```js
const plus=(a,b)=>a===-Infinity?b:b===-Infinity?a:Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
function check(k,p){
 const r=k*Math.sqrt(2*p),logr=Math.log(r);
 let term=0,d=0,B=-Infinity,C=-Infinity;
 for(let j=1;j<=k;j++){
  const l=j-1;
  term+=2*(logr-Math.log(j));
  d+=Math.log1p(-l/k)+2*Math.log1p(-(l+0.5)/k)-Math.log1p(-(l+1)/(2*k));
  B=plus(B,term);C=plus(C,term+d);
 }
 const a=-5*r*r/(4*k),b=53*r**3/(48*k*k);
 return [C-B-a,C-B-a-b];
}
const fixtures=[
 ["kp constant",k=>.8/k],
 ["kp^(3/2) constant",k=>.3*k**(-2/3)],
 ["growing cubic scale",k=>.15*k**(-.6)]
];
for(const [name,p] of fixtures){
 const ks=[1001,10001,100001,1000001];
 const rows=ks.map(k=>check(k,p(k)));
 if(Math.abs(rows.at(-1)[1])>.02||!(Math.abs(rows.at(-1)[1])<Math.abs(rows[0][1])))throw Error([name,rows]);
 console.log({name,rows});
}
```
