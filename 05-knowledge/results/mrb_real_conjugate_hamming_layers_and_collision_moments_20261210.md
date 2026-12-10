# A microscopic collision law for the real MRB conjugates

Let μ_N be the uniform law of the **real** conjugates R_N of the finite MRB sum. There is a Hamming lattice of spacing two under the [exact real-sign law](mrb_real_conjugates_exact_rademacher_law_20261210.md), but each lattice layer has a thinner asymptotically Gaussian profile. This yields a jump law and its transition shape for every real collision moment q>1.

Let m be the number of odd primes ≤N/2, put τ_N=√m log N/N, and write

    V = 2−4(log 2)² > 0,    G ~ N(0,V).

For a radius r_N and a uniform sample R_N, define the local mass A_N(r_N)=μ_N([R_N−r_N,R_N+r_N]). Then

    m^((q−1)/2) E[A_N(r_N)^(q−1)]
       → (2/π)^((q−1)/2) / sqrt(q) · E[F(G)^(q−1)].

The function F describes the radius regime:
- Fixed r_N=r>0, r not an even integer: F=2 floor(r/2)+1.
- r_N=2J+sτ_N with integer J≥1 and real s: F(z)=2J−1+Φ((z+s)/√V)+Φ((s−z)/√V).
- r_N=sτ_N with s>0: F(z)=Φ((z+s)/√V)−Φ((z−s)/√V).

Here Φ denotes the standard normal distribution function. At an even fixed radius 2J the factor F is exactly the constant 2J. These are real-embedding collisions: the [complex fixed-radius law](mrb_conjugate_local_limit_and_height_20261210.md) has a different scale and no Hamming jump. None of these laws decides the arithmetic nature of the MRB constant.

## 1. The dyadic prime windows give explicit microscopic variance

Use independent signs ε_p (odd p≤N/2) and ε₂ from the exact real law. Put x_p=(n_p)^(1/n_p) with n_p=p·2^floor(log₂(N/p)), and let b=1+1_(floor(log₂N)≡2 mod 4). The dyadic sign has coefficient D_N=b+O(log N/N) (D_N here denotes that coefficient, not the algebraic degree). Define

    K_N = Σ_p ε_p + b ε₂,         xbar = m^(−1) Σ_p x_p,
    w_p = (N/log N)(x_p−1),       d_p=w_p−m^(−1)Σ w_p.

Then the normalized microscopic displacement Z_N=(R_N−E R_N−xbar K_N)/τ_N equals

    Z_N = m^(−1/2) Σ_p d_p ε_p + O(m^(−1/2))

uniformly, since the remaining dyadic coefficient is D_N−b xbar=O(log N/N).

The empirical law of n_p/N tends to the uniform law on [1/2,1]. To check it, split by j=floor(log₂(N/p))≥1. On any fixed j and fixed subinterval [u,v]⊂[1/2,1], the count is (v−u)·N/(2^j log N)+o_j(N/log N) by the prime number theorem. The omitted j≥J tail has limsup relative mass O(2^(−J)), since p≤N/2^J. Sum the geometric weights and divide by m~N/(2log N). Uniformly over p, w_p=N/n_p+o(1), so the limiting first and second moments of w_p are 2log 2 and 2, respectively. Consequently the bounded d_p satisfy Σd_p=0 and m^(−1)Σd_p²→V.

## 2. The conditional law on one layer

For the odd signs alone write L_N=Σ_p ε_p. If k is an attainable layer with k/m→θ∈(−1,1), then conditioned on L_N=k the sum m^(−1/2)Σ d_p ε_p tends to N(0,(1−θ²)V). In particular this convergence, in distribution functions, is uniform over |k|≤B√m for every fixed B. For the full layer K_N=k, the same central assertion follows by mixing over ε₂=±1; the two odd target layers are k−b and k+b, and the remaining O(m^(−1/2)) displacement is uniform.

Here is a direct proof conditioning on the *exact* lattice value. Generate ε_p=2I_p−1 with independent Bernoulli variables of probability π_m=(1+k/m)/2. Conditioning on ΣI_p=mπ_m gives the same uniform subset of the fixed size as the independent fair signs. For a Fourier test t on the microscopic displacement, the conditional characteristic function is the ratio of the integrals over u∈[−π,π] of

    ∏_p E exp(i(u+2t d_p/√m)(I_p−π_m))

and of the same product at t=0. This is integer Fourier inversion for the layer; Σd_p=0 removes any extra centering phase. On |u|≤m^(−2/5), the logarithm of the product is

    −π_m(1−π_m)(m u² + 4t² m^(−1)Σ_p d_p²)/2 + o(1)

uniformly for fixed t. The linear term is zero, the mixed term cancels, and the cubic remainder is O_t(m(|u|+m^(−1/2))³)=o(1). On the complement the Bernoulli modulus is bounded by exp(−c dist(u+2t d_p/√m,2πZ)²), with c bounded below since π_m stays away from 0 and 1; the shifts are o(m^(−2/5)), so the product's integral there is exponentially small in m^(1/5). The ratio tends to exp(−(1−θ²)Vt²/2), proving the assertion; uniformity on central layers follows by applying this sequential argument to any hypothesized bad sequence. Gaussian continuity yields uniform convergence of the distribution functions.

Finally K_N/√m tends to a standard normal, and on its spacing-two lattice with |k|≤B√m, Stirling gives

    √m Pr(K_N=k) = sqrt(2/π) exp(−k²/(2m)) + o(1)

uniformly. The independent bounded dyadic shift bε₂ does not change this local estimate. It follows from the conditional convergence that (K_N/√m,Z_N) tends jointly to independent N(0,1) and G.

## 3. Count the neighboring layers before taking moments

Write p_k=Pr(K_N=k). Given a central sample with K_N=k and Z_N=z, within bounded z, a nearby sample in layer k+2j differs from it by 2j·xbar+τ_N(Z'_N−z). For any bounded collection of j the weights p_(k+2j)/p_k tend uniformly to one, and the conditional microscopic law in the second sample is Gaussian uniformly across these layers. Since xbar−1=O(log N/N)=o(τ_N), this yields the following limit for the ratio of local mass to p_k.

For fixed non-even r each interior layer contributes one and each exterior layer zero, including the sample's own layer among the interior ones. For r_N=2J+sτ_N, the 2J−1 interior layers contribute one each; the layer k+2J contributes Φ((z+s)/√V) and k−2J contributes Φ((s−z)/√V). For r_N=sτ_N only the same layer contributes, with the restriction |Z'_N−z|≤s. These are exactly the three functions F. The convergence is uniform for central k and bounded z. There can be only a bounded number of relevant layers to check: the unscaled difference R_N−E R_N−K_N is bounded uniformly, since the sum of all x_p−1 and the dyadic correction are bounded by the exact real-sign theorem.

The latter observation also gives the global bound sup_R A_N(r_N)≪m^(−1/2) at these bounded radii, since every layer weight is O(m^(−1/2)). Thus tightness in (K_N/√m,Z_N) permits the central computation to pass to real moments, with no extra hypothesis for 1<q<2. If U is an independent standard normal, the resulting factor from the layer weight is E exp(−(q−1)U²/2)=1/√q. This proves the formula. For q=2 the transition factors simplify to 2J−1+2Φ(s/√(2V)) at J≥1 and 2Φ(s/√(2V))−1 at J=0, by subtracting two independent microscopic Gaussians. In particular no continuum normal approximation on the √m scale alone can predict the jumps at radii 2,4,6,….

## Finite variance check and archive controls

The replay enumerates actual sign layers for moderate N. If the layer sum is k, its variance identity is exactly (1−(k/m)²) Σd_p²/(m−1). This checks the finite-population normalization separately from the limit.

~~~js
const isPrime=n=>n>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
for(const N of [32,48,64,80]){
  const vals=Array.from({length:N/2},(_,i)=>i+1).filter(p=>p>2&&isPrime(p)).map(p=>{
    const n=p*2**Math.floor(Math.log2(N/p));
    return N/Math.log(N)*Math.expm1(Math.log(n)/n);
  });
  const m=vals.length, avg=vals.reduce((a,b)=>a+b,0)/m;
  const d=vals.map(x=>x-avg), v=d.reduce((a,b)=>a+b*b,0);
  const table=Array.from({length:2*m+1},()=>[0,0,0]);
  for(let mask=0;mask<2**m;mask++){
    let k=0,z=0;
    for(let j=0;j<m;j++){const s=(mask>>j)&1?1:-1;k+=s;z+=s*d[j]/Math.sqrt(m);}
    const x=table[k+m];x[0]++;x[1]+=z;x[2]+=z*z;
  }
  for(let k=-m;k<=m;k+=2){
    const [n,s,t]=table[k+m];
    if(Math.abs(s/n)>1e-12||Math.abs(t/n-(1-(k/m)**2)*v/(m-1))>1e-12)throw Error([N,k]);
  }
}
~~~

- [Frontier-plateau energy statistics](https://github.com/eliottcassidy2000/math/commit/007125f5ccb3fe4ddb6411dfa47c12fcb2e2dab7) distinguishes the largest cell from its whole profile. Here uniform control of layer masses is needed even for fractional moments.
- [The S₆ Jucys–Murphy power-sum audit](https://github.com/eliottcassidy2000/math/commit/f4d327dd7d066cae1307de193c6392472bde5310) suggests checking what the integer observations miss. Here exact conditioning and a global bound supply all real collision orders, not moment extrapolation.
- [Binary cubics and tournament orientations](https://github.com/eliottcassidy2000/math/commit/d5d2b15a500910dd924a53a1d09aabc828951723) distinguishes a retained orientation mark from a coarser discriminant. Here the Hamming mark survives even when the macroscopic Gaussian has erased it.
