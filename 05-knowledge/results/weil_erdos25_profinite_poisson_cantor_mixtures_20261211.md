# Profinite Poisson mixtures for Erdős 25, with a continuous rate

The [shared-pole law](https://github.com/eliottcassidy2000/math/commit/39b8cc85bf5d90f097d6d2be45ac675c93d9b8ff) and [its conditional residue version](https://github.com/eliottcassidy2000/math/commit/e81f154fadda85debb02d72e262ea39a66231078) give a finite mixture for fixed congruence gates. The mixture need not be finite. For filters approximable in density by regular gates, the remote marked count is Poisson **conditional on a Haar profinite output residue**, with a rate defined as an L¹ limit. In particular one irrational slope can produce an exactly uniform random rate, or a singular continuous Cantor rate. It is not enough to average the rates before taking the Poisson law. This is a restricted case of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not a result for arbitrary phases.

## The class of regular gates

Let α be transcendental, α_i=λ_iα+μ_i∈(0,1), with positive rational λ_i and rational μ_i. In slope i, use n=floor((j+α_i)m), with m in a selected set. A regular gate of modulus Q_i specifies a Jordan-measurable set G_(i,r,f) in [0,1]×T^d for each r=m mod Q_i and f=floor(α_i m) mod Q_i; the tested values are ({α_i m}, β m mod 1). Assume 1,β₁,…,β_d independent over Q(α); d=0 is allowed. This includes the phase-interval gates already treated in the finite residue theorem. The vector and moduli may vary between approximants below.

Use pole s=(j+μ_i)/λ_i, D/(Q_i λ_i) a positive integer for every label. In addition to x_s={n/[D(α+s)]}, keep y_s=nβ/[D(α+s)] mod 1. Conditional on n≡u mod Q=lcm Q_i, these are jointly independent Haar coordinates at distinct poles, by [Weyl's criterion](https://zenodo.org/records/2425535). To check it, a rational relation first splits by the linear independence over Q(α). Each coefficient is then a rational function of α whose only possible poles are the distinct −s. Transcendence and the residue at each formal pole force all coefficients to vanish. The rational progression merely rescales the frequencies by Q and adds a location shift.

At a pole center η=λ_i t_i/D, let v be the backward distance into its hit interval in units of 1/[D(α+s)]. The old exact relations are {α_i m_i}=v and f≡u−jt_i mod Q_i. For the new coordinates the exact tested torus point is
```
(D/λ_i) y_s + β v/[λ_i(α+s)]  mod 1 .
```
In particular common hits share *both* v and y_s, with different integer multiplication maps; taking independent torus marks for the labels could give the wrong intersection. The shift is uniformly O(1/s). Its effect on the leading table is o(1) in Haar measure by the null boundaries: each map (v,y)→(v,(D/λ_i)y) preserves product Haar. For boxes with finitely many interval sides the measure error is O(1/s). Thus at pole s the mark probabilities are (c_A(s,u)+o(1))/[D(α+s)], where c_A integrates the exact label subset A over (v,y), summed over centers, with the small shifts omitted. Choose an integer P with λ_i P divisible by every corresponding Q_i; then c_A repeats mod P. The limiting rate per unit log width is
```
ρ_A(u) = (1/(DP)) Σ_(s in [0,P)) c_A(s,u).
```
At any fixed finite bank the different pole marks are independent conditional on u. On s∈[J,e^τ J] their squared nonempty probabilities sum to O(1/J). Expanding the generating product gives independent Poisson(τρ_A(u)) mark counts. Equivalently a one-pole coupling to independent Poisson marks costs O(p_s²): allow zero or one mark on both sides first, and charge the probability of at least two in the Poisson total. Summing gives the usual [law-of-small-numbers estimate](https://msp.org/pjm/1960/10-4/pjm-v10-n4-p11-s.pdf). All these claims are about the count vector after taking the integer census first. They hold jointly on finitely many disjoint log windows.

## Approximation: from a finite residue to a profinite environment

Suppose each actual modulus set M_i can be approximated arbitrarily closely in upper natural density of symmetric difference by the regular gates above, simultaneously for finitely many labels. Write U for Haar measure sampled on the profinite integers. Regard every finite rate table as a cylinder function of U by reduction modulo its Q.

For two regular banks P and P', couple their actual hits on the same integers n, conditioning on output residues modulo a common refinement. At a pole, changing one or more labels changes the vector of nonempty mark indicators in L¹ by at most twice the number of changed labels. In slope i layer j the image of a modulus mismatch set under m→floor((j+α_i)m) has upper density at most d̄(P_i △ P'_i)/(j+α_i); the map is injective for remote layers. The sum of 1/(j+α_i) over poles in a window of width τ tends to τ, since the poles for i are spaced by 1/λ_i. Consequently, by summing the per-pole means, averaging the output residue, and then sending J→∞,
```
Σ_A ||ρ_A[P]−ρ_A[P']||_(L¹(U)) ≤ 2 Σ_i d̄(P_i △ P'_i).
```
This argument does not require the rotation vectors from the two different approximants to be jointly independent. It proves that the rates converge in L¹ to a nonnegative, approximant-independent environment ρ_A(U).

For any fixed bank the count laws for M_i exist: coupling to the regular approximants costs no more than the same summed mismatch bound, which tends to zero as the approximant improves. For remote banks the error is bounded by (τ+o(1))Σ_i d̄(P_i △ M_i). Independent Poisson counts of rates ρ and ρ' can in turn be coupled with total variation error at most τΣ_A |ρ_A−ρ'_A| by adding the differing Poisson intensities coordinatewise. Combining the two estimates gives the claimed mixed limit, and the same proof works for joint count vectors on disjoint windows. By retaining any fixed residue cylinder in the coupling, it also gives the joint law with U: conditional on U, the marks and disjoint-window increments are independent with the stated intensities. There is no assertion about pointwise conditioning on one full profinite integer in the original integer sequence.

## Uniform and Cantor mixing made by one slope

Use one slope α∈(0,1) transcendental. For each k≥0 take moduli with v₂(m)=k+1. Keep them only when bit k (bit 0 is the units bit) of floor(αm) is 1 and when {αm} lies in an interval of length (2r)^k, where 0<r≤1/2 is fixed. Truncating k<K changes the moduli by upper density at most 2^(-K−1), because all omitted m are divisible by 2^(K+1). Each component is a finite regular gate and the components are disjoint.

Every such m is 0 modulo 2^(k+1), so the bit test reads bit k of the **output** n, independently of the layer j. This group contributes rate 2^(-k−2)(2r)^k B_k(U) = r^k B_k(U)/4, where B_k are the independent fair dyadic digits of Haar U. Thus
```
R(U) = (1/4) Σ_(k≥0) r^k B_k(U).
```
At r=1/2 this is Uniform[0,1/2], and at r=1/3 it is the middle-third Cantor law rescaled to [0,3/8]. Neither is a finite congruence mixture. For the uniform example a window of width τ has empty probability 2(1−exp(−τ/2))/τ, mean τ/4, and variance τ/4+τ²/48. Compactly supported mixing laws are identifiable from the count pgf (or its factorial moments), so no finite set of Poisson rates gives the same uniform mixture. This is a concrete case where conditioning on finitely many residues gives only a finite approximation to the correct intensity.

## Exact finite control

Rational brackets for α=(e−2)/3 verify 54,000 inverse-clock and floor-digit equivalences. The integer bit-reversal check enumerates 16,382 residue cells over truncations K=1,…,13 and gives each uniform-grid rate exactly once in its row. These checks verify the gate and the finite tables, not the limiting Poisson argument.

```js
// alpha=(e-2)/3, bracketed by the positive exponential series.
const N=30n;let F=1n;for(let k=2n;k<=N;k++)F*=k;
let S=0n,f=1n;for(let k=0n;k<=N;k++){if(k)f*=k;S+=F/f;}
const den=3n*F*N, lo=(S-2n*F)*N,hi=lo+1n;
const ceil=(x,y)=>(x+y-1n)/y;
function strictFloor(a,b,d){if(a/d!==b/d)throw Error("bracket");return a/d;}
function level(m){let k=-1;while((m&1n)===0n){m>>=1n;k++;}return k;}
let inverse=0,hit=0;
for(let j=5n;j<=40n;j++)for(let n=1n;n<=1500n;n++){
  let m=ceil(n*den,j*den+lo);
  if(m!==ceil(n*den,j*den+hi))throw Error("inverse precision");
  let z=strictFloor(m*lo,m*hi,den),k=level(m),row=j*m+z;
  let byFloor=k>=0&&row===n&&((z>>BigInt(k))&1n)===1n;
  let a=(j*den+lo)*m-n*den,b=(j*den+hi)*m-n*den;
  if(!(a>0n&&b<den)&&!(a>den))throw Error("phase precision");
  let byClock=k>=0&&b<den&&((n>>BigInt(k))&1n)===1n;
  if(byFloor!==byClock)throw Error("gate mismatch");inverse++;hit+=+byClock;
}
let rateCells=0;
for(let K=1;K<=13;K++){
 const bins=new Uint8Array(2**K);
 for(let u=0;u<2**K;u++){
   let scaled=0;
   for(let k=0;k<K;k++)if((u>>k)&1)scaled+=2**(K-k-1);
   bins[scaled]++;
 }
 if(bins.some(z=>z!==1))throw Error("nonuniform truncated table");
 rateCells+=bins.length;
}
console.log({inverse,hit,rateCells});
```

## Three archive draws

- [Smith Poisson under full residue conditioning](https://github.com/eliottcassidy2000/math/commit/9af4983a815cd2e82a3daf4c86d8f29db66b1552) keeps an inhomogeneous rate after revealing an exact residue. Here retaining the output fiber is what keeps the rates honest.
- [The marked totient spike clock](https://github.com/eliottcassidy2000/math/commit/5c2f0d14fbce1cffd8a989e0c216aa5abf912589) removes a finite-core approximation by controlling the total probability error on a log window. The same order of limits is essential for profinite rates.
- [The Collatz residue audit](https://github.com/eliottcassidy2000/math/commit/7963cc1cf18ed60d579227a577a465d62f8968aa) separates a genuinely uniform error bound from a ceiling that depends on residues. Here the summed mismatch bound is uniform in the *starting* pole, but the intensity genuinely remembers all the residue digits.
