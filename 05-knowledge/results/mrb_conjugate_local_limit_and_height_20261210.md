# A local limit and sharp height for finite MRB sums

Let S_N=Σ_(n≤N)(−1)^n(n^(1/n)−1), and let Y_N be a uniform actual conjugate of S_N. For every fixed r>0,

    sup_(z∈C) | N Pr(|Y_N−z|≤r) − r² exp(−|z|²/N) | → 0.

This is a fixed physical radius, not a disk on the √N macroscopic scale of the [global Gaussian limit](mrb_conjugate_circular_central_limit_20261210.md). In particular, the absolute logarithmic Weil height satisfies

    h(S_N) = (log N−γ)/2 + o(1),

where γ is Euler's constant. Equivalently the monic minimal polynomial has Mahler measure exp(D_N((log N−γ)/2+o(1))), with D_N the [exact degree](mrb_exact_partial_sum_degree_20261210.md). Neither claim determines the arithmetic nature of the real MRB limit.

## 1. Fourier control out to every fixed physical band

Put W_N=Y_N/√N and use the characteristic-function convention φ_N(t)=E exp(i⟨t,W_N⟩) for t∈R². Its limit is exp(−|t|²/4) by the global CLT; the uncentered mean differs by O(N^(−1/2)) on this scale. We show, for every fixed B>0,

    ∫_(|t|≤B√N) |φ_N(t)−exp(−|t|²/4)| dt → 0.

For |t|≤N^(1/8), use q>N^(3/4) as private denominator primes, conditional on smaller primary characters. Each occurs in only its own block n=qk. The [large-prime variance calculation](mrb_large_prime_gaussian_conjugate_factor_20261210.md) gives conditional covariance V_q I/2 with ΣV_q→log(4/3)>0: replace each weight x_n² by one and use reciprocal-prime Mertens. Also the normalized block norm is at most 2√N/q≤2N^(−1/4). For a block X and its independent conditional copy X', the squared characteristic modulus is E cos(⟨t,X−X'⟩). The cosine inequality for arguments of modulus at most 1 gives |E exp(i⟨t,X⟩)|≤exp(−c|t|²V_q) in the indicated range for large N. Multiply the conditional bounds and integrate over the smaller coordinates. Thus |φ_N(t)|≤exp(−c'|t|²) in this low band, sufficient for dominated convergence.

For the remaining band N^(1/8)<|t|≤B√N use just the primes q>N/2: their only term is n=q, so their physical contribution, even conditioned on all other coordinates, is a uniform q-th root of unity times x_q (the minus sign is irrelevant to the bounds). There are ≫N/log N such terms. When |t|/√N≤1/8 the small-cosine argument for these single terms gives

    |φ_N(t)| ≤ exp(−c |t|²/log N).

Its integral on the stated high band tends to zero. When 1/8≤|t|/√N≤B, the finite regular polygon average approaches the circle average of exp(iρ cos θ) uniformly in direction and ρ in a compact interval away from zero. This follows from the uniform Lipschitz Riemann-sum error O_B(1/q) since x_q→1. That circle average has modulus strictly below one at every nonzero ρ: equality in the triangle inequality would force the continuous integrand to have constant phase. Compactness gives a uniform gap, and multiplication over q>N/2 now bounds |φ_N(t)| by exp(−c_B N/log N). This proves the integrated estimate, with no approximation of the embeddings by freely chosen summand phases.

## 2. Remove the smoothing at fixed radius

Choose a real two-dimensional random vector U with a nonnegative probability density proportional to the product of (sin x/x)^4 in its two coordinates, interpreted continuously at zero. It has a finite second moment, positive mass around zero, and Fourier transform of compact support (the one-dimensional fourth power is the transform of the fourfold convolution of an interval indicator). Write U_s=sU for s>0, independent of Y_N.

For each fixed s, the density of (Y_N+U_s)/√N converges uniformly to g(z)=π^(−1)exp(−|z|²) by Fourier inversion. Indeed its Fourier transform is φ_N(t) E exp(i⟨t,U_s⟩/√N), vanishes outside a fixed multiple depending on s of √N, and the multiplier is at most one and tends pointwise to one. The integrated estimate and Gaussian integrability give convergence in L¹ of these transforms. In particular for each fixed r,s the smoothed disk probability times N equals r² exp(−|z|²/N)+o(1), uniformly in z, because g is uniformly continuous.

For an absolute constant C and every fixed s, for all sufficiently large N (depending on s),

    sup_z Pr(|Y_N−z|≤s) ≤ C s²/N.

In fact multiply the event by the independent fixed positive probability that |U_s|≤s and use the upper density bound for Y_N+U_s in the disk of radius 2s. The constant here is independent of s. Cover the symmetric difference of two radius-r disks whose centers differ by u by squares of side s. It lies within distance |u| of the original circular boundary, so the number of squares is O([r(|u|+s)+(|u|+s)²]/s²), by enlarging the annulus by the square diameter. Each such square is in a disk of radius s. With u=U_s, the uniform concentration estimate therefore bounds the error between unsmoothed and smoothed probabilities by O((rs+s²)/N), using the finite second moment of U. First take N→∞ with s fixed, then take s→0. This proves the fixed-radius law without requiring the atomistic empirical measure to have a density.

## 3. Logarithmic integrability and height

Each x_n is an algebraic integer, so S_N is one as well, and h(S_N)=E log max(1,|Y_N|). Consequently

    h(S_N)−(log N)/2 = E log max(N^(−1/2),|W_N|).

The upper tail is uniformly integrable by the bounded second moments of W_N, from exact orthogonality of the radical characters (apart from the fixed 2,4 duplicate). For the lower tail use the fixed-scale concentration with s=1 and cover a physical disk of radius √N r by O(1+Nr²) unit disks. Hence Pr(|W_N|≤r)≤C'(r²+1/N) for all r; integrating this bound from log cutoff L to (log N)/2 gives O(exp(−2L)+(log N)/N) for the truncated lower tail. Weak convergence now suffices after bounded truncation. For the limiting circular Gaussian G, |G|² has the exponential law of mean one, and

    E log |G| = (1/2) ∫_0^∞ exp(−x) log x dx = −γ/2.

This supplies the constant in the height, which does not follow from weak convergence alone.

## Replay and archive connections

A small check compares regular polygon factors with the continuum circle factor in the fixed physical-frequency regime. It checks sampled frequencies and directions, not the uniform gap proof.

~~~js
function factor(q,rho,angle) {
  let x=0,y=0;
  for(let k=0;k<q;k++){
    const w=rho*Math.cos(2*Math.PI*k/q-angle);
    x+=Math.cos(w);y+=Math.sin(w);
  }
  return [x/q,y/q];
}
let maxGap=0, maxModulus=0;
for(const q of [31,101,251])for(const phi of [0,.013,.57,1.9])
for(const rho of [.125,.5,1,2,4,8,16]){
  const a=factor(q,rho,phi),b=factor(8192,rho,0);
  const gap=Math.hypot(a[0]-b[0],a[1]-b[1]);
  if(gap>2*Math.PI*rho/q+1e-10)throw Error("Riemann bound");
  maxGap=Math.max(maxGap,gap);maxModulus=Math.max(maxModulus,Math.hypot(...a));
}
console.log({maxGap,maxModulus});
~~~

- The [May tournament root-spectrum census](https://github.com/eliottcassidy2000/math/commit/2e58995b8873c473708c9a8c4a00693f8e31b7f6) separates exceptional root regimes from the full spectrum. Here the small-disk bound is the additional root control needed before taking a logarithmic average.
- The [runner endpoint-grid blind spot](https://github.com/eliottcassidy2000/math/commit/5f6af772d469cbcc65e59e6f290a1899e5809bf4) cautions against promoting a coarse grid into a local exclusion. Here bounded physical Fourier bands and a separate unsmoothing argument are what pass from a macroscopic law to actual fixed-radius counts.
- The [cyclotomic period ledger](https://github.com/eliottcassidy2000/math/commit/0a67991de88b973d65331f91c8b87c4536f7b45d) keeps phase information before taking an aggregate. Here the real-part Riemann sum of a regular polygon supplies a strict high-band gap, independent of angle.
