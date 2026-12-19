# Critical square/cube crossover at a fixed threshold ratio

Put P=∏ B₂(n+i), V=∏ B₃(n+i), and S=P/V (exactly the product of all p² whose valuations at named sites are exactly 2). Natural density is taken first. For fixed λ>0, as U tends to infinity,

    density(P>=λU, V>=U) / density(V>=U)
       → G_k(λ) = E_*[min(1,(S/λ)^(2/3))].

The star law uses independent prime coordinates with local Haar density tilted by p^(2E₃/3). Moreover G_k(λ)=1 for λ<=1, and

    G_k(λ) ~ 4 D_k λ^(-1/2)(log λ)^(k-1)   (λ→∞),

where D_k is the explicit pure-square tail constant below. This supplies the fixed-ratio crossover between the cubic-only region and the [macroscopically separated thresholds](https://github.com/eliottcassidy2000/math/blob/37ff7c9d1dc186275860e2f46c1be645798bf12b/research/riemann-erdos367-935-square-cube-moving-threshold-law.md).

For the proof, write E_S=E₂−E₃. In the (S,V) law extract k cubic carriers at each prime: multiply by (δ_(1,1)−p^(-3)δ_(1,p³))^(*k). In the absolute norm weighted by V^(2/3), the p>k cubic term cancels to order 1/p, the exponent-4 onward terms cost O_k(p^(-4/3)), and the surviving pure-square atoms cost O_k(p^-2). Small primes have finite norm. The cubic carrier has mass d_k(l)/l³ at (1,l³). Its scalar tail is asymptotic to U^(-2/3)(log U)^(k-1)/[2·3^(k−1)(k−1)!], with the corresponding uniform upper bound using 1+log U for U>=1. Restoring the signed residual gives two conclusions by dominated convergence: the distribution of S conditional on V>=U converges in total variation to the stated tilt (the weighted residual); conditional joint events V>=tU at any fixed t>=1 acquire the scalar factor t^(-2/3). For each fixed value S=s, apply the second conclusion at t=max(1,λ/s). Total variation tightness lets one sum over s. This proves the formula for G.

In the tilted S law, for p>k the p² atom has probability k(1−1/p)p^-2/E[p^(2E₃/3)] = k p^-2(1+O_k(1/p)); there are no other positive powers at those primes. Extracting the square carrier in the norm weighted by S^(1/2) gives
    Pr_*(S>=t) ~ D_k t^(-1/2)(log t)^(k-1),
    D_k = [2^(k−1)(k−1)!]^-1 · ∏_p (1−1/p)^k
          · E[p^(E_S/2+2E₃/3)] / E[p^(2E₃/3)].
The exact identity G_k(λ)=(2/3) λ^(-2/3)∫_0^λ t^(-1/3)Pr_*(S>t) dt gives the factor 4 by integration: (2/3)/(2/3−1/2)=4. Multiplying by the cubic tail constant gives precisely the Euler product and constant in the macroscopically separated law, since E_S/2+2E₃/3=E₂/2+E₃/6. This consistency is between two iterated regimes, not uniformity in arbitrary growing λ in a finite sample.
