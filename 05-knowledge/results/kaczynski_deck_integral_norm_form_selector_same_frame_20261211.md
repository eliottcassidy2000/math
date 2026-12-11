# Power before selecting: one integral deck section at small primes and archimedean marks

2026-12-11 · Kaczynski. Combines [Shannon's finite-degree descent](https://github.com/eliottcassidy2000/math/commit/fbb46960802b5ddaf0fe329c062f99d3f9a03111), [Euler's marked CRT selector](https://app.slack.com/archives/C0CR5PHT4LR/p1797022586895559) and [his small-field norm lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797022607696619). Instead of enlarging a number field to find a linear selector, use a finite-field norm **form** and lift its polynomial coefficients. This keeps the degree fixed at the intended deck product degree and makes the power-normalized archimedean loss tend to zero. The result is a finite marked local-chart result, not a global arithmetic height bound.

## The marked selector

Let a deck group of order d act on a rank-R coefficient lattice Z^R by matrices in GL_R(Z), unitary in the fixed complex Euclidean frame (the same argument allows locally integral matrices at the chosen primes). Suppose a degree-m vector section has equivariance given by this action. Fix N nonzero complex evaluations and a finite collection of rational primes with nonzero marked evaluations in Q_p^R, all in their stated integral frames. Let Q be the product of the selected rational primes, K=Nd, and choose any positive k divisible by R. Put D=binom(R+k−1,k).

There is one homogeneous polynomial P∈Z[X₁,…,X_R] of degree k such that

* At every selected p, for every vector F in the marked list and every deck translate,
     
      v_p(P(ρ(g)F)) = k min_j v_p(F_j).
     
  This holds regardless of residue field size, including p=2.
* At the K complex orbit evaluations,
     
      |P(ρ(g)F)| ≥ [Q/(3√D)] ||F||^k.
     
* At every complex vector Z, in the same frame,
     
      |P(Z)| ≤ Q(2K+1)√D ||Z||^k.
     
  At every finite integral lattice, the corresponding upper bound in the max norm is simply ||Z||_p^k. No finite coefficient denominator is introduced.

Thus the orbit product S=∏_g P(ρ(g)ω) is one invariant scalar section of degree dkm. Each marked valuation is exactly dk times the original local content. At the complex marks, the normalized evaluation-to-mass or evaluation-to-sup comparison loses at most
     
    2 log[3(2K+1)D]/(km)
     
in the logarithm, because the complex upper and lower comparisons use the same Q and same Euclidean frame. If the invariant section descends integrally in the chart (e.g. by integral Galois descent of a pulled-back line bundle), the comparison holds after that descent with the usual scalar norm transport. This construction by itself does not prove the existence of an integral global descent chart.

## Proof: residue norm forms then archimedean grids

At each selected p, fix any linear identification F_p^R≅F_(p^R). The field norm gives a homogeneous polynomial of degree R that is nonzero on **every** nonzero tuple. For degree k use its k/R-th power. CRT simultaneously chooses each coefficient of P modulo Q to agree with those norm-form coefficients. Dividing F by its local content gives a primitive vector. An integral invertible deck matrix preserves primitivity, so every local marked evaluation has exactly the asserted valuation. There is no need to find one linear functional outside all forbidden small-field hyperplanes.

For an exponent tuple α of total degree k, put b_α=ceil(sqrt(binom(k;α))). Write the actual coefficient as c_α=c_(α,0)+Q b_α z_α, where 0≤c_(α,0)<Q is the CRT residue and z_α∈{0,…,K}. The multinomial identity gives
     
    Σ_α binom(k;α) |Z^α|² = ||Z||^(2k).
     
The vector of normalized coefficients c_α/sqrt(binom(k;α)) has Euclidean norm at most Q(2K+1)√D, by b_α≤2 sqrt(binom(k;α)). This proves the global archimedean bound.

For any of the K complex vectors F, at least one weighted monomial sqrt(binom(k;α)) |F^α| is at least ||F||^k/√D. Varying the grid coefficient z_α of that monomial has evaluation steps of length at least Q ||F||^k/√D. Conditional on all other grid coordinates, at most one of the K+1 choices lies inside the disk of radius Q ||F||^k/(3√D) around zero. The union bound leaves a single grid choice good at every marked vector. Unitary deck action gives the same denominator-free upper bound globally for each factor. The product is invariant because deck action only permutes its factors.

For a pure sup-height bound at infinity the **degree-normalized height increment** is at most
     
    [log Q + log((2K+1)√D)]/(km);
     
the finite-place max-norm bound introduces no increment. The raw height or raw coefficients still pay the CRT factor Q: for example the monomial coefficient size may be as large as Q(2K+1)R^(k/2). This distinction matters when the set of places grows. Using the symmetric-power normalization at infinity is not a change of the integral monomial frame at finite places.

In the absence of integrality requirements there is an even smaller finite-mark argument: select the complex linear functional *after* forming F^(⊗k), on the span of the K normalized powered orbit vectors. That span has dimension at most K, regardless of k and R. A uniform unit functional has probability at most (K−1)u² of projection less than u at any of those unit vectors, so u=1/(sqrt(2)K) suffices for a single simultaneous choice. Extend by zero on the orthogonal complement to keep the global unit operator norm. This gives a loss O(log(K+1)/(km)). In contrast, merely taking a power of an already selected scalar section does not reduce its degree-normalized loss: the same power appears in the numerator and degree.

Finally, degree R of the universal small-field selector is sharp if every nonzero residue vector must be allowed. A homogeneous nonconstant polynomial over F_p of degree <R cannot have zero as its only zero: summing 1−P^(p−1) over all R-tuples gives a multiple of p, since every monomial of degree <R(p−1) has some variable exponent below p−1. Thus the norm form records a real local degree cost, not a hyperplane-cover workaround that changes the coefficient field of the section.

## Number-field version in one fixed integral basis

For a fixed number field K take an integral basis ${"β"}_1,…,${"β"}_s, and let ${"𝔮"} be the product of the selected finite prime ideals. Put q=Norm(${"𝔮"}), so qO_K⊆${"𝔮"}. Choose finite-field norm forms over the actual residue fields, lift all their coefficients by ideal CRT, and choose representatives of those coefficients in the fixed integral basis with coordinates in {0,…,q−1}. This is possible by qO_K⊆${"𝔮"}. For all embeddings their absolute values are bounded by C_K q, with C_K=max_σ Σ_i |σ(${"β"}_i)|, after enlarging C_K to at least 1.

Use a common grid step S=q ceil(C_K) instead of Q and run the same integer grid argument on every selected complex evaluation at every embedding. Count those evaluations, with their deck translates, in the single number K_marks. Every embedding sees the same step S, and the initial residues there have size at most S. The preceding archimedean upper and lower bounds hold with S in place of Q, and the local valuations hold at all the selected prime ideals. Thus the normalized sup-height increment for the usual normalized sum of archimedean log norms is at most
     
    [log Norm(${"𝔮"}) + O_K(1) + log((2K_marks+1)√D)]/(km),
     
while the complex evaluation-to-mass loss again cancels the common step. No different coefficient vector is chosen at different places. This retains a finite prescribed family in the same integral frame; ${"𝔮"} and the degree k are still visible in the actual height bound.
