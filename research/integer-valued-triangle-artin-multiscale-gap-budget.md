# A shared positive clock has a logarithmic gap-resolution budget

[Euler’s single-gap clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6369cd7d8d4e7106c7bd98a3fcb9efb0753640d1/sources/split-witt-artin-optimal-gap-grid-clock.md) achieves and needs an exponent of order Nδ when one lower frequency separation δ is supplied. What if the *same clock* must perform well at many possible gap scales? The answer is a budget sum over bands. Across L dyadic bands, an equally strong normalized guarantee has exponent **Θ(Nδ/L)** at scale δ, not Θ(Nδ) simultaneously. The lower bound includes correlated positive clocks; the upper bound stays on [the same one-grid physical bank](https://github.com/eliottcassidy2000/math/blob/59ba09fcaeb900e2937bd36ccdd79c2bbf0ebc19/research/integer-valued-triangle-artin-linear-read-band-clock.md).

## Lower bound in the positive-clock model

Let X≥0 be a compactly supported random time and F(z)=E exp(i z X). For the convention used here log suppression is −log|F(v)|, a nonnegative function on the real line. There is an exact one-sided logarithmic budget:

    integral over R of [−log|F(v)|]/v² dv ≤ π E X.

Indeed F is analytic and bounded by one in the upper half-plane. At iy (y>0), Jensen's disk inequality under a Möbius map gives
`π^(−1) integral [y/(v²+y²)]·[−log|F(v)|] dv ≤ −log F(iy)`.
One can apply the disk inequality at radius less than one and use Fatou for the nonnegative integrands; all finite real points have the continuous boundary values. Positivity also gives F(iy)=E exp(−yX)≥exp(−y E X) by Jensen on the Laplace integrand. Divide by y and send y down to zero by monotone convergence. This charges each actual frequency band; a finite-dimensional approximation or a lower bound on individual spectral gaps is not needed.

Now let (X,Y) have any joint positive law on X,Y≥0, X+Y≤N. Choose disjoint dyadic intervals I_i=[δ_i,2δ_i] (endpoints do not matter), inside [0,2R]. Suppose the cubic off-diagonal multiplier is ≤exp(−b_i) whenever a nonzero difference has magnitude in that band and the other difference is zero. These are actual triples in a radius-R spectrum, so a uniform cubic test for an unknown spectrum must cover them. Each marginal separately obeys |F(v)|≤exp(−b_i) on ±I_i. Its budget therefore implies

    sum_i b_i/δ_i ≤ π min(E X,E Y) ≤ π N/2.

The coefficient 1/δ_i comes from the integral of 1/v² over both signs of [δ_i,2δ_i]. In particular, if b_i≥cNδ_i on L such bands, then c≤π/(2L). This logarithmic loss is in the physics of one positive shared clock, not an artifact of a particular uniform increment or independent axes.

## Matching construction with positive weights and a single mesh

Fix an upper in-band difference Ω≥2δ_i for all the chosen bands and a mesh 1/M with M≥max(2,Ω). Allocate weights w_i≥0 with sum≤1. In **each** input port, for band i convolve K_i independent uniform steps on j/M, 0≤j<L_i, where

    L_i = ceil(2π M/δ_i),
    K_i = floor[N w_i M/(2(L_i−1))].

Take X and Y as independent copies of that multiscale sum. Their total possible time is at most N. Each such step has multiplier at most 1/2 for δ_i≤|v|≤Ω, by the same sine-denominator calculation as in the single-gap theorem. Every other multiplier has modulus at most one. Thus a triple with either difference in I_i has leakage at most

    2 exp(−c N w_i δ_i)

for an absolute c. The other port can have any in-band difference, including zero. For b_i≥log 2 one can equivalently use ceil(b_i/log 2) steps and meet exact leakage exp(−b_i) if sum_i b_i/δ_i is at most a sufficiently small absolute multiple of N; the rounding cost is absorbed by b_i≥log 2.

Uniform w_i=1/L gives the matching normalized exponent Nδ_i/L over all selected bands, up to absolute constants and the harmless rounding prefactor. If the possible lower gap is allowed to vary over [δ₀,Ω] rather than being named, L is of order 1+log(Ω/δ₀). More generally the w_i can encode priority by scale; the lower bound gives the same ℓ¹ budget on requested normalized exponents. Taking any summable positive w_i on the infinitely many downward dyadic bands yields an anytime fixed-frequency design (only finitely many K_i are nonzero at any finite N). For example w_i proportional to (i+1)^(−1−ε) sacrifices a log-power of the gap scale without needing to declare a minimum gap.

Every input and sum remains on the same one-dimensional mesh, so the three ports require O(1+MN) physical addresses and one convolution, not a dimension per band. If desired, Hoeffding trims the two clocks to intervals of width O(sqrt(N log(1/ε)·sum_i w_i/δ_i)), capped by N, at O(B³ε) input-product error for bounded response B. To get the asymptotic cubic comparison one also uses that at least one fixed band has positive allocation, so the physical times grow in probability. Incoming observation errors and high-frequency spectral tails are still independent of the multiplier budget.

## Archive transfers

- [Sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) singles out a summable quantity over geometric windows. Here the exact integrated charge is not guessed: a Poisson bound yields the dyadic sum of the normalized rejection exponents.
- [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md) separates the radial budget from individual ordinate identification. The clock need not name a single zero; it spends explicitly declared time on its gap bands.
- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) keep the shared sum port fixed while adding a new internal mode. New gap layers convolve into the same physical row rather than increasing the port dimension.

The replay constructs eight bands on one mesh and checks the guaranteed leakage lower exponents at a finite collection of frequencies (the proof covers the full intervals).

```js
const N=200000, M=64, levels=8;
const ds=Array.from({length:levels},(_,i)=>2**(i-7));
const steps=ds.map(d=>Math.ceil(2*Math.PI*M/d));
const K=steps.map(L=>Math.floor(N*M/(2*levels*(L-1))));
const time=2*K.reduce((s,k,i)=>s+k*(steps[i]-1)/M,0);
if(time>N+1e-12)throw Error('time');
const magn=(v,L)=>Math.abs(Math.sin(L*v/(2*M))/(L*Math.sin(v/(2*M))));
const tests=ds.map((d,i)=>{
 let min=Infinity;
 for(let j=0;j<=40;j++){
  const v=d*(1+j/40);
  const log=-K.reduce((s,k,h)=>s+k*Math.log(Math.max(Number.MIN_VALUE,magn(v,steps[h]))),0);
  if(log+1e-9<K[i]*Math.log(2))throw Error('leakage');
  min=Math.min(min,log);
 }
 return {gap:d,steps:K[i],targetLower:K[i]*Math.log(2),observedLower:min};
});
console.log({time,tests});
```

This is a minimax readout theorem for positive Artin clocks after divisor location, not a proof of Artin holomorphy or GRH.
