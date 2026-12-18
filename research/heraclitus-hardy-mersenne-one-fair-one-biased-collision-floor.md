# A fixed biased block leaves a collision floor beside a balanced block

The [separately pinned product window](https://github.com/eliottcassidy2000/math/blob/1ed83d041c36a1f2eb39651a06f4c497bf283fa6/research/heraclitus-hardy-repunit-separately-marked-blocks-product-window.md) assumes that every block's bias tends to zero. Here is the exact two-block correction at the boundary of that hypothesis. It also contrasts with the [global even-block pointwise estimates](https://github.com/eliottcassidy2000/abstract-structures/blob/5f244d951e403df5c3980369315ca5f82b5e6b0b/abstract-concepts/central-even-block-repunit-wheel-parity-constant.md): enforcing separate weights is a different condition.

Choose independent length-L blocks with prescribed first weight L/2+o(√L) and prescribed second weight p_L L with p_L→p∈(0,1). Reduce their sum modulo 2^L−1. Let h=p(1−p) and
```
ρ = (1−2p)² (1−2h)/(1+2h).
```
The limiting chi-square defect from the uniform residue law is exactly (1−ρ²)^(−1/2)−1. For an exactly balanced first block, the Bernoulli collision eigenvalue is 1/2 identically before conditioning. Nevertheless the conditional collision defect has a positive limit for p≠1/2, because the **Gaussian determinant** changes, not the Perron exponential. This is a collision result only; it does not by itself rule out total variation tending to zero.

## Proof

Keep four separate binary marks (two per collision copy), with Bernoulli parameters u,v and u′,v′. The three collision carry states are −1,0,+1 as usual. The exact row-sum identity gives
```
2λ = 1 + A(u,v,u′,v′)(1−2u)(1−2v)(1−2u′)(1−2v′),
```
where A is the parity expectation under the normalized left Perron vector. This vector is analytic near (1/2,p,1/2,p) because the matrix is primitive for all parameters in (0,1). At those parameters the column difference d₂ probability is h/4 and d₁ is 1/4: convolve the difference of two fair bits with the difference of two p-biased bits. Each row sums to 1/2. For the doubled Markov matrix the symmetric stationary weights satisfy π_+=π_−=h π₀ (stationarity at state +1 gives π_+=(h/2)π₀+π_+/2). Therefore A=(1−2h)/(1+2h).

In four exponential mark coordinates, the Hessian of the log Perron value is the independent Bernoulli Hessian diag(1/4,h,1/4,h) plus the Hessian of the normalized log Perron value from the row-sum identity. At the limiting parameters the only nonzero corrections are the two symmetric mixed entries pairing the two fair blocks: the logistic derivative is 1/4 at fairness, so the entry is A(1−2p)²/4 = ρ/4. The limiting determinant is reduced relative to the independent one by the factor 1−ρ². It stays positive because p is interior. All normalized gradient excesses vanish at exact fairness, and are o(L^(−1/2)) under the stated sub-Gaussian-width perturbation; similarly 2^L λ^L→1 since log(2λ)=O((u−1/2)²) on the equal-copy vector. The torus is aperiodic by the same zero-state and state-one self-loops as in the separately pinned calculation; their support remains present at these interior biased parameters. Thus the four-dimensional saddle prefactor differs from the independent four-count probability by precisely (1−ρ²)^(−1/2), with no exponential correction. Multiplying the conditional collision probability by 2^L−1 yields the stated limit.

For p=1/4, h=3/16 and ρ=5/44, giving defect 44/√1911−1. Both this computation and the product window apply to integer repunit fibers, not to prime-conditioned histograms.
