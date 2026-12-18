# Growing-order correlation moments: a diffusive theta crossover

[Littlewood’s determinant](https://github.com/eliottcassidy2000/math/blob/d0a1d3bba624ff88e6c57d354fdeb4af6ecfc119/research/littlewood-gilbreath-deadline-spectrum-fredholm-trace.md) handles fixed orders. This note lets the order grow. Write T for log span, a=e−1, B=T+e, and σ_j²=(1+ω_j²)^(-1) for the nonconstant continuum correlations. The root phase is
`Tω_j + atan(aω_j) + atan(ω_j) = jπ, j≥1`.
Indeed the left endpoint condition gives a cosine of phase atan(aω) and the right one advances the angle to −atan(ω) modulo π. The sum of the three phases is strictly increasing from zero to infinity. In particular jπ/B≤ω_j≤jπ/T.

Put M_r=Σ (σ_j²)^r. There are three regimes for T→∞ and r→∞:
- If r/T²→0, then M_r is asymptotic to T/(2√(πr)).
- At r/B²=s in a compact subset of (0,∞), write θ(s)=Σ_(j≥1) exp(−s(πj)²). More precisely,
```
M_r = θ(s)
    + s[1/(2B²) − 2(a³+1)/(3B³)] Σ_(j≥1) (πj)^4 exp(−s(πj)²)
    + O(B^−4).
```
The error is uniform for s in any such compact set. The endpoint masses matter already through the effective length B.
- If r/T²→∞, then M_r/(σ_1²)^r→1. Thus fixed-moment trace and the highest-correlation limit are not interchangeable.

**Proof.** For the first regime, compare the two frequency grids jπ/T and jπ/B. Integral comparison for a decreasing function sandwiches M_r between (T/π)I_r−1 and (B/π)I_r with I_r=∫_0^∞(1+x²)^(-r) dx. Rescaling by √r gives √r I_r→√π/2. One can dominate by a Gaussian for x≤1 and bound the tail on x≥1 by 2^(-r/2) times the integral of (1+x²)^(-r/2). This proves the relative result even when r/T² tends to zero arbitrarily slowly.

For the middle regime put z=jπ. Inverting the phase for j≤B^(1/10) gives ω=z/B+(a³+1)z³/(3B⁴)+O(z⁵/B⁶), by the arctangent Taylor remainder and the lower derivative bound T. Expanding r log(1+ω²) then gives s z²−s z⁴/(2B²)+2s(a³+1)z⁴/(3B³)+O_s((z⁶+z⁸)/B⁴). Exponentiation has a remainder bounded by a fixed polynomial in z times exp(−s z²/2)/B⁴. Sum these remainders. For B^(1/10)<j≤B, the lower grid bound and log(1+x)≥x/(1+x) bound the omitted tail by a Gaussian tail. For j>B, split off half the exponent and bound each term by (1+π²)^(-r/2) times the remaining summable grid, of total O(B+1). Thus both phase cutoffs cost less than any fixed power of B.

For the last regime, divide every summand by the first. For 2≤j≤B, the bounds jπ/B≤ω_j, ω_1≤π/T give log((1+ω_j²)/(1+ω_1²))≥c j²/B² with an absolute c for T large (since B/T→1). The resulting Gaussian sum tends to zero. For j>B the preceding exponential tail continues to be negligible after division since log(1+ω_1²)=O(T^−2). No result on prime-gap heights follows.

Numerical replay; the scaled residual printed here uses only the B^−2 term, so it tends to the explicit B^−3 correction.
```js
for(const T of [10,20,40,80,160]){
 const B=T+Math.E,r=Math.round(B*B/10),s=r/(B*B);
 let exact=0,theta=0,correct=0;
 for(let j=1;j<=Math.ceil(8*B);j++){
  const z=j*Math.PI;let lo=z/B,hi=z/T;
  for(let k=0;k<55;k++){let w=(lo+hi)/2;if(T*w+Math.atan((Math.E-1)*w)+Math.atan(w)<z)lo=w;else hi=w;}
  const w=(lo+hi)/2;
  exact+=Math.exp(-r*Math.log1p(w*w));
  const a=Math.exp(-s*z*z);theta+=a;correct+=a*s*z**4/(2*B*B);
 }
 console.log(T,exact,theta,(exact-theta-correct)*B**3);
}
```
