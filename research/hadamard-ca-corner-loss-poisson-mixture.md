# Mixed Poisson law for losses at exposed CA corners

Extend the [two-front evolving background law](https://github.com/eliottcassidy2000/math/blob/d65f88bea2e47700cdfa60b5eadd44079ce3aa56/research/hadamard-ca-evolving-background-frontier-quarter-power-law.md) to a finite set V of lattice offsets with |V|≥3. The update at x reads x−v, v∈V. Start with one marked site against a homogeneous background and a uniformly random q-symbol table. Let M be the number of distinct exposed vertices of conv(V) under consideration.

At the extremal site tv for an exposed vertex v, an exposing linear functional shows each input except (t−1)v lies outside the prior perturbation cone (t−1)conv(V). Every operative truth-table row therefore has a unique nonbackground input, in the named slot v. Distinct exposed slots use disjoint sets of such input rows; since |V|≥3, at least one other slot even agrees between two candidate rows, so different backgrounds cannot cause a collision between the row families. The homogeneous rows are also disjoint. Conditional on the homogeneous orbit, all M corner losses are therefore independent Bernoulli(Fμ,λ), with Fμ,λ the one-front failure probability given its transient μ and period λ.

This gives the exact finite-q law of the number of corners that lose full speed: a Binomial(M,Fμ,λ) mixture. For fixed k specified corners,
     
    q^(k/4) P(all k fail) → (π/2)^(k/2) E[Λ^(k/2)],
    E[Λ^a] = 2^(a/2) Γ(1+a/2)/(a+1).
     
The limiting random variable Λ is the product of independent uniform [0,1] and Rayleigh(1) variables. Higher moment convergence uses the same bound Fμ,λ ≤ μ/q+C√(λ/q)+C/q and the Gaussian tail bound for μ+λ.

If the geometry grows with q so that M/q^(1/4)→γ>0, the number of losses tends instead to a **mixed Poisson** law with random parameter γ√(πΛ/2). Indeed, MF→γ√(πΛ/2) in distribution and MF²→0 in probability. For every t∈[0,1], bounded convergence of the conditional generating function (1−(1−t)F)^M gives the mixed-Poisson generating function. For a hypercube neighbourhood one may select an arbitrary subset of the available 2^d exposed corners to realize the desired growth. This counts failures at named full-speed corner trajectories, not components of the subsequent boundary.
