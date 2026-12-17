# Pool the Chowla root classes and read only one full octave

The [root-conditioned Chowla transfer](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) used maximal initial intervals, a maximum over roots, and arbitrarily high logarithmic savings. At the same exponent, none of those three requirements is necessary. This is a conditional analytic reduction, not a proof of the new hypothesis.

For odd q put
```
C_q(X) = sum_{X<n≤2X, n odd, q|n(n+2)} λ(n)λ(n+2).
```
**Sufficient input.** Dirichlet GRH and, for some fixed 37/38<θ<1 and η>0,
```
sum_{q≤X^θ, q odd} |C_q(X)| ≪ X/(log X)^(2+η)
```
imply Hardy–Littlewood's full twin-prime asymptotic, equivalently the subquadratic triangle deficit. There is one signed pooled root sum per modulus, on the full octave only. The [balanced-factor criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/d8b4c9a6205147b32d07a945d1a483298a3fe554/research/twin-chowla-criterion-balanced-named-root-factors.md) takes a complementary approach: it narrows the root set while retaining the individual maximal reads. The two inputs are not asserted to imply one another. Also, no optimality claim is made for the logarithmic exponent.

## Smooth the complementary divisor, not the observation window

Write P(t)=t(t+2), choose fixed 2−θ<r<39/38, and let L=X^(2−r). Let ψ be a fixed C² cutoff with ψ=1 on [0,1], ψ=0 on [2,∞), and 0≤ψ≤1. In the exact [Λ₂ selector](https://github.com/eliottcassidy2000/math/blob/1818afa771ead69e3c927bed929d6ea37a9ad0cf/research/hardy-littlewood-deficit-selberg-determinant-two-mobius-rays.md) decompose the weight log²(P/d) into its short part with multiplier 1−ψ(P/(dL)) and long part with ψ(P/(dL)). The short part is supported in d≤5X^r for large X and equals the original weight for d≤X^r/3. It gives the entire constant before dividing the selector by two.

Here are the details for importing the cutoff rather than assuming a new discrepancy bound. The [signed endpoint bound](https://github.com/eliottcassidy2000/math/blob/554af7ca88a343aa1b0a099438553c9d9e0afefb/research/hardy-littlewood-inverse-paired-endpoint-frequency-gain.md) on GRH gives power-saving discrepancy for the signed Möbius sum after replacing the root count by its CRT density, uniformly in X≤t≤2X and hard product d≤D≤5X^r. Use slightly more exponent slack to absorb the factor 5. Apply two-dimensional summation by parts to this difference measure with weight (1−ψ(P(t)/(dL)))log²(P(t)/d). Its boundary variations and mixed integral are O(log³ X): on a dyadic d interval the scaled derivatives in t,d are O(log² X), because derivatives of ψ are supported at 1≤P/(dL)≤2; summing over O(log X) such intervals suffices. The error remains o(X). In the continuous CRT part, remove the cutoff by the signed log-moment tails for μ(d)ρ(d)/d from the Λ₂ selector, where ρ(d) counts roots. This changes only d>X^r/3, and the cutoff has bounded variation in d there; apply partial summation separately to the three log moments after expanding log²(P/d). Their tails beat all fixed log powers, so the change is o(X). The resulting main term is 4C₂ X for the selector, i.e. 2C₂ X for the twin correlation.

For the long part set l=P/d. The weight now depends only on l: W(l)=λ(l)log²(l) ψ(l/L). The identity μ(d)=λ(P)λ(l) μ²(P/l) leaves the true squarefree gate. Expand that gate with square divisors and truncate at e≤log^K X. As in the original transfer, a discarded start has a square factor f² in n or n+2 with f>log^(K/2)X, so there are O(X/log^(K/2)X+√X) such starts. The divisor-moment estimate for their contribution costs O(τ(P)² log²X) per start and Cauchy–Schwarz gives o(X) for large fixed K. The log powers in K affect no main range exponent.

What remains is **exactly**, after this truncation,
```
sum_{q odd≤2L log^(2K) X} C_q(X) ·
  sum_{e≤log^K X, e²|q} μ(e) W(q/e²).
```
There is no t cutoff and no residue-specific coefficient. Different roots can be summed with their original signs before taking absolute values. This is the same distinction as the archive's [primitive conductor port tests](https://github.com/eliottcassidy2000/math/blob/60f6dbdf06addc2600905e2f5fdb4c3d2341d54e/research/dirichlet-grh-primitive-port-cycles-and-erasure-threshold.md), but in the opposite direction: rooting is needed to establish the discrepancy estimates, whereas the completed complementary coefficient is constant on the root fiber and requires only its total.

## Pay for repeated square divisors without asking for every log power

The inner coefficient is O(log²X·g(q)) with g(q)=2^(#{p:p²|q}), counting only e with μ(e)≠0. Using a full divisor function here unnecessarily charges every prime of q already to exponent one. Since q≤X^θ and roots occupy at most ρ(q)=2^ω(q) residue classes, |C_q|≪Xρ(q)/q. For each fixed real k>1,
```
sum_{q≤X^θ} g(q)^k |C_q(X)| ≪_k X(log X)^2.
```
Indeed the absolute Euler product at the harmonic cutoff has p-local factor 1+2/p+O_k(1/p²). The O_k term is summable (the extra weight starts at p²), so the bound follows from the product for squared harmonic divergence. Thus Hölder bounds the remaining sum by
```
O_k(log²X · (sum |C_q|)^(1−1/k) · (X log²X)^(1/k))
 = O_k(X (log X)^(−η+(4+η)/k)).
```
Choose k>(4+η)/η. This is o(X). Since 2−r<θ the bank stays inside the hypothesized range. The power-saving cutoff handles the unshifted input under GRH, not the shifted C_q sums. Octave telescoping, the negligible proper-prime-power terms, and partial summation give the usual twin count and triangle deficit.

**Finite audit and scope.** On 1,799 admissible (n,q) with odd 3≤n≤401 and q≤4n, directly expanding μ²(P/l) and regrouping q=l e² gave the same coefficient, and the number of squarefree e matched g(q). At a single odd prime q, two root tape sums can be +m and −m: a maximal-root test records m, whereas the pooled tape is zero. This is a distinction of observables, not an assertion that Liouville realizes the toy example. The new input still asks for a moving power-level theorem for a signed Liouville pair. It is not supplied by [logarithmically averaged fixed-form Chowla–Elliott](https://arxiv.org/abs/1509.05422).
