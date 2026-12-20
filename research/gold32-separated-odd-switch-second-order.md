# Second-order correction for the separated odd-return switch

[Gauss's uniqueness result](https://github.com/eliottcassidy2000/math/blob/1123af20b5b72e81c5a755b3a9d857bf99edb21a/research/gauss-gold32-widely-separated-odd-switch-global-uniqueness.md) and [Euler's uniform first correction](https://github.com/eliottcassidy2000/math/blob/dbe9baf356085cd2939d3bf13915710ee5bd33c7/research/euler-gold32-separated-odd-switch-uniform-correction.md) locate the separated odd-length tie. Use their notation: ε is the probability of an inactive step, n,m are odd with m/n→∞, a_n is the exact one-inactive-step coefficient, and ε₀=(a_n√(2πm))⁻¹. On the crossing bracket their estimates give
```
ε* / ε₀ = 1 + (n−1/2)ε₀ + [(32n²−16n−1)/24] ε₀² − 1/(4m)
          + O((n/m)^(3/2)).
```

The constant is absolute, including when n is fixed. For n→∞ the second-order relative correction is asymptotic to n/(3m). For fixed n the term −1/(4m) cannot be dropped: it lives at the same order as the three-inactive-step correction, although it comes from the *other* walk.

## The two sources of curvature

At the short end set A=n−1. The exactly-one-inactive term is a_n ε (1−ε)^A. The leading exactly-three term, divided by a_n ε, is
```
[binom(n,3)/n] · [q_(n−3)/q_(n−1)] ε² = (n−1)² ε²/6,
q_(2j)=binom(2j,j)/4^j.
```
This follows from q_(n−3)/q_(n−1)=(n−1)/(n−2) for n≥3, and the contribution is zero at n=1. Thus
```
R_n(ε)/(a_n ε) = 1 − A ε + B ε² + O((nε)³),
B = (n−1)(4n−7)/6.
```
For completeness the terms with at least five inactive steps and at most 3n/4 inactive are bounded by C(nε)^5/√n, since the conditioned ordinary return is O(n^−1/2). Above 3n/4, mark five inactive steps and apply a binomial upper-tail bound to the remainder (ε≤1/4): for sufficiently large n this gives O((nε)^5 exp(−cn)). Bounded odd n are covered directly with an absolute constant. The one- and three-term binomial remainders are uniformly O((nε)^3) after division.

At the long end write v=1−ε. Near zero the Fourier logarithm is
```
log(ε+v cos θ) = −v θ²/2 + (v−3v²) θ⁴/24 + O(θ⁶).
```
On a fixed neighborhood its derivatives and majorants are uniform for ε≤1/4. Gaussian integration gives a relative fourth-order correction (1/v−3)/(8m), since the fourth standard Gaussian moment is 3. More explicitly the sixth-order remainder and the square of the quartic term each integrate to O(m⁻²) relative to the Gaussian term (one can cut at |θ|≤m^−2/5, with exponentially small positive-lobe tails). The negative lobe is O(m⁻¹ᐟ² exp(−2mε)) as in Euler's estimate. Expanding the variance and fourth-order coefficient then gives
```
√(2πm) R_m(ε) = 1 + ε/2 + 3ε²/8 − 1/(4m)
                  + O(ε³+ε/m+m⁻²+exp(−2mε)).
```

At the bracket nε=O(√(n/m)) and mε≫√(m/n). Equate the two expansions and write x=ε*/ε₀. The existing first correction yields x=1+(A+1/2)ε₀+O(n/m). In the equation
```
x = 1 + (A x + 1/2) ε + (3/8 − B x) ε² − 1/(4m) + remainder,
```
replace ε by xε₀ and use that first correction on the right. The quadratic coefficient is 2A²+(3/2)A+5/8−B = (32n²−16n−1)/24. Discarded mixed terms such as nε₀/m are O((n/m)^(3/2)). For n=1 the formula gives the explicit absolute m^−3/2 coefficient (5/(16π)−1/4)/√(2π). This is a fixed-length check on the need for the long-lobe term.

This keeps the two corrections in one common bracket, analogous to the [marked-moment readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) rather than merging them before normalization. It concerns a lazy-walk comparison, not an inference about elliptic rank.

## Numerical sanity check, not the error proof

```js
function shortCoef(n){
 const A=n-1, B=(n-1)*(4*n-7)/6;
 return [A,B,2*A*A+1.5*A+5/8-B];
}
function coef(n){let z=n;for(let i=1;i<=(n-1)/2;i++)z*=1-1/(2*i);return z;}
function rr(k,e){ // scaled two-endpoint quadrature; discarded tails at x=14
 const L=14,J=10000,v=1-e;
 function f(x){const d=2*v*Math.sin(x/(2*Math.sqrt(k)))**2;
 const g=Math.exp(k*Math.log1p(-d));
 const h=2*e+d<1?Math.exp(k*Math.log1p(-2*e-d)):0;
 return g-h;
 }
 let s=f(0)+f(L);for(let i=1;i<J;i++)s+=(i%2?4:2)*f(i*L/J);
 return s*L/(3*J*Math.PI*Math.sqrt(k));
}
for(const n of [1,3,9,31]){
 const m=1000001, an=coef(n), e0=1/(an*Math.sqrt(2*Math.PI*m)),[A,B,V]=shortCoef(n);
 let lo=e0/2,hi=2*e0;
 // Exact short coefficient via conditioning on the odd inactive count.
 function sr(e){let u=(1-e)**n,z=0;for(let j=1;j<=n;j++){u*=((n-j+1)/j)*e/(1-e);
 if(j%2)z+=u*coef(n-j+1)/(n-j+1);}return z;}
 for(let j=0;j<50;j++){const e=(lo+hi)/2;if(sr(e)<rr(m,e))lo=e;else hi=e;}
 const eps=(lo+hi)/2, approx=e0*(1+(A+.5)*e0+V*e0*e0-1/(4*m));
 if(Math.abs(eps/approx-1)>4*(n/m)**1.5)throw Error("second-order check");
 console.log({n,m,eps,approx});
}

```
