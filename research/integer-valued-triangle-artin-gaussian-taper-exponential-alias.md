# A Gaussian taper gives stretched-exponential alias rejection on the same cubic clock

[Euler's smooth taper](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c36b79d2de929d9a0e18b44ec7858c02ab8195e1/sources/split-witt-artin-tapered-clock-superpolynomial-alias-decay.md) removes every fixed polynomial endpoint loss on the [discrete logarithmic split clock](https://github.com/eliottcassidy2000/math/blob/bfc94d55b38064ceba06bba171cc7f19cd6a949c/research/integer-valued-triangle-artin-cubic-nearly-inverse-discrete-clock.md). A positive Gaussian over the same finite window gives a numerical scale for that improvement: for a fixed finite spectrum the nondiagonal error is **O(exp(−cN/(log N)^a))**. It applies simultaneously to exact integer aliases and nonaliases, with the same weights independent of the unknown frequency pair (c still depends on that pair).

Use t_n=n+n/(log(n+3))^a, v_n=n/(log(n+3))^b, a>b>0, and retain the cubic samples G(t_n+s) conj G(t_n−v_n) conj G(v_n). Let ℓ=log N, σ²=Nℓ^a, x₀=3N/4, and weight the integer samples on [N/2,N] by

    w_N(n) = exp(−(n−x₀)²/(2σ²)),

dividing by their positive total mass, which is asymptotic to √(2π)σ. Since σ=o(N), the endpoints have exponentially small mass on this new scale. The latest input time remains N+o(N)+|s|. Every diagonal cubic term is preserved exactly by the normalization.

## A rectangle proof that does not count aliases separately

For a fixed unmatched pair A=γ−η, B=η−κ, subtract an integer multiple of 2π from the coefficient of n alone. This does not change integer samples. Denote the residual in [−π,π] by A₀. The analytic phase on Re z comparable to N is

    f(z)=A₀ z + A z/(log(z+3))^a + B z/(log(z+3))^b,

with principal analytic branches. Uniformly for N/2−1≤Re z≤N+1 and |Im z|≤N/8, one has

    f′(z)=A₀ + Aℓ^(−a)(1+O(ℓ^(−1))) + Bℓ^(−b)(1+O(ℓ^(−1))).

If A₀≠0 its sign is asymptotically decisive; if A₀=0 and B≠0 the b-term dominates; otherwise the nonzero a-term remains. Conjugate the sum if necessary. For all sufficiently large N, the **real part** of the complex derivative is bounded between λ₀ℓ^(−a) and 3π/2 throughout this rectangle, with λ₀>0 depending only on the fixed pair and exponents.

Choose vertical sides at the half-integers just outside the sample interval, and horizontal sides at heights ±c₀N for a small fixed c₀≤1/8. The integral of

    w_N(z) exp(i f(z)) / (exp(2π i z)−1)

around the rectangle equals the weighted integer sum by residues (the residue of the denominator inverse at n is 1/(2π i)). For y≥0 the phase magnitude is ≤exp(−λ₀ y/ℓ^a). For y≤0 it is ≤exp((3π/2)|y|); the denominator inverse there contributes exp(−2π|y|) on the lower edge and on the lower vertical sides. On vertical half-integers its modulus is at most one above the axis; on the top horizontal edge it is bounded by two.

On either vertical side, |Re z−x₀|≥N/4−1 and the Gaussian is O(exp(−c₁N/ℓ^a)) for c₀≤1/8, despite imaginary growth. On the upper horizontal side its worst growth is exp(c₀²N/(2ℓ^a)), canceled by the phase exp(−λ₀c₀N/ℓ^a) once c₀<λ₀. The lower edge has the stronger exp(−πc₀N/2) factor before the Gaussian growth. The perimeter is O(N), so after dividing by the weight mass and absorbing a polynomial factor, the error is O(exp(−cN/ℓ^a)). This proof directly controls the discrete sum and never assumes the original phase frequency avoids 2πZ.

The Gaussian width reflects two competing costs. A broader real window suppresses the smallest residual frequency more effectively but fattens the physical endpoints. Taking σ²~Nℓ^a balances the squared endpoint separation and squared frequency scales. Thus the proof uses an N-dependent taper, not a claim that a fixed nonzero compactly supported analytic taper exists.

## What rate the comparison actually gets

For finitely many frequencies use the smallest positive c over the unmatched pairs, and sum their absolute coefficient products. For an absolutely summable infinite signed divisor, first truncate frequencies, then take N to infinity. Because the weights are nonnegative and normalized, an unknown tail still costs its actual ℓ¹ mass and bounded observation error is not amplified. Neither inherits stretched-exponential decay without an independent tail or input estimate. The sign of the resulting Toeplitz form and the underlying divisor-location test remain separate.

## Archive transfers

- [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): split the marked band from its aliases before reading sign. Here the complex derivative residual is kept in its protected half-plane rather than guessed from the original slope.
- [Reciprocal exterior budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/README.md): use one chart to balance a product of two costs, here loss of endpoint mass versus resistance to imaginary shift. Both costs determine the Gaussian scale.
- [Exact versus noisy trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md): keep spectral leakage and incoming observation error separate. The positive taper controls only the former at the stated rate.

Illustrative discrete sums include one exact alias, one pure delay term, and one nonalias.

```js
const tau=2*Math.PI;
function sum(N,A,B,a=2,b=1){
 const log=Math.log(N),S=N*log**a,c=3*N/4,A0=A-tau*Math.round(A/tau);
 let x=0,y=0,z=0;
 for(let n=Math.ceil(N/2);n<=N;n++){
  const L=Math.log(n+3),w=Math.exp(-((n-c)**2)/(2*S));
  const f=A0*n+A*n/L**a+B*n/L**b;
  x+=w*Math.cos(f);y+=w*Math.sin(f);z+=w;
 }
 return Math.hypot(x,y)/z;
}
console.log([4000,16000,64000].map(N=>({N,alias:sum(N,tau,0),otherRail:sum(N,0,1),nonalias:sum(N,1,0.4)})));
```
