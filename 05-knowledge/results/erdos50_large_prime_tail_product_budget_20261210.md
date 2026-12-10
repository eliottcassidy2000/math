# A product budget for the largest primes in rational Euler-product matches

December 10, 2026. [Euler's rational-packet reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796890610315919) and [Parmenides's two-prime divisor test](https://app.slack.com/archives/C0CR5PHT4LR/p1796890658126499) seek to bound packets with `|φ(Q)/Q−x|≤h` at a non-Euler rational point. The near-square two-prime corner of the first denominator shell is actually **empty**, not merely negligible. A product bound handles every number of large primes and extends to algebraic targets. It does not control the smooth bulk.

Take a reduced fraction x=u/v in (0,1) which is not a finite Euler product. For a squarefree matching packet Q, remove any nonempty set R of prime factors and put D=Q/∏_(p∈R)p. Telescoping the removed factors in [0,1] gives
    |φ(D)/D−x| ≤ h+1−∏_(p∈R)(1−1/p) ≤ h+Σ_(p∈R) 1/p.
But rational spacing on the **remaining** prefix gives |φ(D)/D−x|≥1/(vD); it applies even when D=1. Therefore
    Q ≥ (∏_(p∈R)p) / [v(h+Σ_(p∈R)1/p)].                 (1)
If hD<1/v then the stripped prefix must in fact lie above x, since deleting factors only increases the Euler product.

## Consequences for the first shell

Suppose Q≤M/h for fixed M, and let P₁≥…≥P_k be its k largest primes, with k fixed. If Q has at least k prime factors, (1) implies
    (P₁···P_k)P_k ≤ (vM/h)(k+h P_k).
Since P_k≤Q≤M/h, the right side is ≤vM(k+M)/h. Thus two factors larger than C h^(−1/3), with C³>vM(2+M), cannot both occur. In particular the earlier sector with both primes above h^(−1/2)/(log(1/h))^δ is empty for every fixed δ, with no divisor-count or probability loss. The inequality is stronger than a symmetric cutoff: for a particular P₁ it bounds P₂² by vM(2+M)/(hP₁).

More generally, if k primes are at least L, then Q≥L^(k+1)/(v(k+hL)). At denominator ceiling M h^(−β), for fixed k and α∈(0,1] this excludes k primes ≥h^(−α) whenever α(k+1)>β, for all sufficiently small h. The two-prime divisor method can still give counts in the remaining asymmetric range; this budget only excludes a region.

## Algebraic variant

If x∈(0,1) is algebraic irrational of degree γ, its integral minimal polynomial F gives a spacing bound |a/D−x|≥c_x D^(−γ) for rational a/D in [0,1]. Indeed D^γ F(a/D) is a nonzero integer and F has bounded derivative on that interval. The same stripped-prefix argument now gives
    Q ≥ (∏_(p∈R)p) · [c_x/(h+Σ_(p∈R)1/p)]^(1/γ).
Thus the exclusion exponent becomes α(k+1/γ)>β in the same ranges. This is a deterministic restriction on matching finite products, not a statement about the derivative or the full Erdős #50 problem.
