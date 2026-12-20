# Second-order fixed-quota correction and the shifted bipartite crossing

[Neményi's signed quota correction](https://github.com/eliottcassidy2000/math/blob/a47e96f1de8bbe90d2878688ec43729eeb2d1c6a/research/nemenyi-selector-signed-fixed-quota-curvature.md) has a uniform next term. In particular the finite bipartite crossing is shifted even though the limiting curvature is zero.

Take r of N physical reads uniformly, with K in a core. Let g(j) be any success fraction for a uniformly chosen j-subset of distinct core sites, extended by zero for j>K. Set F(μ)=E[g(Z)] for Z Poisson with mean μ=rK/N, and put

    δ=1/r+1/K,   a=δ−1/N,   b=1/r²+1/K²−1/N².

For the true fixed-quota success P,

    P = F − (a/2) μ² F″
          + ((a²−b)/4) μ² F″
          + (a²/2−b/6) μ³ F‴
          + (a²/8) μ⁴ F⁽⁴⁾ + O_μ(δ³).

The error is uniform over all g valued in [0,1], covering larger suffix obstructions as well as pairs. In the critical window r,K proportional to √N and μ bounded it is O(N⁻³⁄²).

## Coefficients and uniform remainder

Use the Newton expansion against the binomial moments of the actual hypergeometric count and its Poisson analogue. Their moment ratio is B_j=(r)_j(K)_j/[(N)_j μʲ] for j≤min(r,K) and zero after. For j≤min(r,K)/2 expand the logarithm of the product. With S1=Σ_(i<j)i and S2=Σ_(i<j)i², this gives

    −log B_j = a S1 + (b/2)S2 + O(δ³ j⁴).

The constants are absolute because every input to the Taylor expansion is at most 1/2. Also 0≤−log B_j≤δj² and its difference from a S1 is O(δ²j³). The quadratic Taylor expansion of exp(−x) for x≥0 therefore yields

    B_j = 1 − a S1 + (a² S1² − b S2)/2 + O(δ³j⁶).

For larger j use 0≤B_j≤1 and δj²≥1, so the same error bound dominates the full expression. Expand S1=(j)_2/2, S1²=[(j)_4+4(j)_3+2(j)_2]/4, and S2=(j)_3/3+(j)_2/2. In the Newton series each falling factorial (j)_s becomes μˢF⁽ˢ⁾. The error is bounded by a constant times δ³ Σ_j j⁶(2μ)ʲ/j!, using |Δʲg(0)|≤2ʲ; this is uniform for bounded μ.

## The finite bipartite sign at zero limiting curvature

For balanced bipartite compatibility, with even core size K, the moving distinct-label forecast is

    F(μ)=exp(−μ)(1+μ+g(2) μ²/2),   g(2)=K/[2(K−1)].

Set r=K and take μ=√2+c/K+o(1/K), achievable by rounding N appropriately. Then

    K² exp(μ) (P−F) → 7/3 − √2 c.

In particular at the limiting crossing the finite quota shift is **positive**, of leading magnitude (7/3)e^(−√2)/K², and its sign switches only after the positive displacement c=7/(3√2). To see the constant, at μ=√2 the moving forecast has exp(μ)F″=(1−√2)/K+O(K⁻²), while the third and fourth derivatives after removing e^(−μ) have leading values μ/2 and 1/2−μ. The first quota term thus contributes 2(√2−1); the second correction's third and fourth derivative terms contribute 10/3 and 1−2√2. The c-dependent term comes from differentiating the limiting curvature μ²/4−1/2 at √2. The small calculation below compares the true hypergeometric probability with its own moving Poisson forecast; not a model of prime adjacency.

```js
function bip(K){
 const r=K,N=Math.round(K*K/Math.SQRT2),mu=r*K/N,g=K/(2*(K-1));
 let l=0;for(let i=0;i<r;i++)l+=Math.log1p(-K/(N-i));
 const p0=Math.exp(l),p1=p0*K*r/(N-K-r+1),p2=p1*(K-1)*(r-1)/(2*(N-K-r+2));
 const P=p0+p1+g*p2,F=Math.exp(-mu)*(1+mu+g*mu*mu/2);
 return [K,N,K*K*Math.exp(mu)*(P-F)];
}
const checks=[64,256,1024,4096,8192].map(bip);
if(Math.abs(checks.at(-1).at(-1)-7/3)>.005)throw Error(JSON.stringify(checks));
console.log(checks);
```
