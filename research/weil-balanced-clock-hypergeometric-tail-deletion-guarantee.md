# Arbitrary balanced-clock deletion batches grow as M/(n log n)

For even n let M=binom(n,n/2). For every fixed c<1 and all sufficiently large n, **any complement-closed batch of at most c M/(n log n) balanced states** can be deleted while all survivors retain strictly positive mass and every proper-cut leakage remains at most 1/(n−1), the optimal value. Log is natural. The previous [signed Gram radius](https://github.com/eliottcassidy2000/math/blob/3e24783387e270e12a9c9dd7ec1b0a8dc950da5c/research/weil-balanced-clock-signed-projector-near-full-deletion-radius.md) was of order M/n² based on an entrywise bound. The gain is a factor of order n/log n. No matching impossibility is asserted.

## A uniform row tail from the exact overlap distribution

Write K(s,t)=M P_(s,t)=1+α[(s·t)²−n²/(n−1)] for the pair read projector. The [signed formula](https://github.com/eliottcassidy2000/abstract-structures/blob/64f52c333970850e345f0490bcbf709bd368784a/abstract-concepts/balanced-clock-signed-gram-positive-continuation.md) gives 0≤α≤1/2 and K≥−O(n). For fixed balanced s and uniform t, write n=2m, J for the number of joint positive ports, and U=s·t=4J−n. Then
```
Pr(J=j) = binom(m,j)²/binom(2m,m).
```
A mode has probability O(n^(−1/2)) by Stirling, uniformly in the parity of m. For j=m/2+l with l≥0, the ratio between successive probabilities is [(m/2−l)/(m/2+l+1)]². Its logarithm is at most −4(2l+1)/(m+1), from log((1−z)/(1+z))≤−2z. Summing from l=0 or l=1/2 produces a factor exp(−4(l²−l₀²)/(m+1)), where l₀=0 or 1/2. Reflect to the negative side. Consequently at each possible U,
```
Pr(U=u) ≤ C n^(−1/2) exp(−u²/[2(n+2)]).
```
Summing the spaced values gives Pr(|U|≥t)≤C' exp(−t²/[2(n+2)]) uniformly in t≥0: starting at the first value ≥t, the extra squared distance at step j is at least 16j², so the remaining discrete Gaussian sum is O(√n).

Let F have density ρ=k/M>0. Split the tail integral for E[U² 1_F] at w=2(n+2)log(C'/ρ). Below w bound the contribution by ρw; above w integrate C' exp(−z/[2(n+2)]) in z=U². This gives
```
E[U² 1_F] ≤ 2(n+2) ρ [log(C'/ρ)+1].
```
Since |K|≤(1+n²/[2(n−1)])+U²/2, the absolute row mass on F is bounded uniformly by
```
θ_F = ρ[1+n²/(2(n−1))+(n+2)(log(C'/ρ)+1)].
```
For ρ≤c/(n log n), the bound is at most c+o(1), uniformly over every shape of F; enlarge C' to at least 1 so the right side increases with ρ. This is the improvement over charging every removed state the near-diagonal entry size. Only a tiny portion can attain large signed overlap.

## The old repair now works at that density

Apply positive continuation to u(λ)=(I−λP_F)^−1 1. The uniform row bound keeps ||u(λ)||∞≤1/(1−θ_F)=O_c(1). At any first zero, the negative-entry bound loses at most O(n)ρ/(1−θ_F)=o(1), so no first zero exists. The surviving masses 1+Pu are likewise positive. Complements and exact pair reads are preserved. For higher even cuts the [named projection residual](https://github.com/eliottcassidy2000/abstract-structures/blob/2191128cddc734e738f1fdd2a336378e60a81c8a/abstract-concepts/balanced-clock-named-cut-residual-projection.md) has norm 1+O(1/n). Its response change is therefore O_c(ρ)=o(1/n), below the uniform higher-cut slack (n−6)/[(n−1)(n−3)]. Odd cuts vanish by symmetry.

The [Petersen six-port example](https://github.com/eliottcassidy2000/abstract-structures/blob/9ac0099e058607de5a394af4c4f3296c70992539/abstract-concepts/six-port-petersen-dual-named-triple-clock.md) separates named higher cuts from the pair bank; this asymptotic proof still needs that separation. The sign argument protects positive survivors, the overlap tail controls the simultaneous linear solve, and the residual test controls the actual readout. None can be replaced by a statement about a generic random deletion batch, since F is arbitrary.

This is a balanced finite-grid guarantee, not a continuous clock or Artin theorem.
